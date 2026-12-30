"""Extract per-region methylation from a modbam file.

Two routes give the same counts:

  1. modkit, when it is on PATH and a reference FASTA is given. One pileup covers all
     reads and a second is partitioned by the HP tag.
  2. An internal MM/ML parser otherwise. It takes CpG sites from the read sequence
     instead of the reference.

Both report a CpG at the position of its forward-strand C, with the two strands combined.
"""

from __future__ import annotations

import itertools
import logging
import shutil
import subprocess
import tempfile
from pathlib import Path

import pandas as pd
import pysam

from methreport.reader import (
    CpGSite,
    RegionMethylation,
    _empty_result,
    cpg_calls,
)
from methreport.regions import get_regions

log = logging.getLogger(__name__)

MODKIT_MIN_VERSION = (0, 2, 0)
_PAD = 100

# ─────────────────────────────────────────────────────────────────────────────
# modkit helpers
# ─────────────────────────────────────────────────────────────────────────────

def modkit_path() -> str | None:
    return shutil.which("modkit")


def modkit_version() -> tuple[int, ...] | None:
    """Parse `modkit --version` output → (major, minor, patch) or None."""
    path = modkit_path()
    if not path:
        return None
    try:
        r = subprocess.run([path, "--version"], capture_output=True, text=True, timeout=10)
        for line in r.stdout.splitlines():
            parts = line.strip().split()
            if len(parts) >= 2 and parts[0].lower() == "modkit":
                return tuple(int(x) for x in parts[1].split(".")[:3])
    except Exception:
        pass
    return None


def modkit_available() -> bool:
    v = modkit_version()
    return v is not None and v >= MODKIT_MIN_VERSION


# ─────────────────────────────────────────────────────────────────────────────
# BAM introspection
# ─────────────────────────────────────────────────────────────────────────────

def bam_has_hp_tags(bam_path: Path, genome: str | None = None, scan_limit: int = 2000) -> bool:
    """Return True if any mapped read carries an HP tag.

    With a genome given, only reads over its DMRs are checked. Otherwise the first
    scan_limit mapped reads are.
    """
    with pysam.AlignmentFile(str(bam_path), "rb") as bam:
        if genome is not None:
            for region in get_regions(genome):
                chrom = _bam_contig(bam, region.chrom)
                if chrom and any(r.has_tag("HP") for r in bam.fetch(chrom, region.start, region.end)):
                    return True
            return False
        mapped = (r for r in bam.fetch(until_eof=True) if not r.is_unmapped)
        return any(r.has_tag("HP") for r in itertools.islice(mapped, scan_limit))


def _bam_contig(bam: pysam.AlignmentFile, chrom: str) -> str | None:
    """Name of a chromosome in this BAM, with or without the chr prefix."""
    for name in (chrom, chrom.removeprefix("chr"), f"chr{chrom}"):
        if name in bam.references:
            return name
    return None


def _bam_uses_chr_prefix(bam_path: Path) -> bool:
    bam = pysam.AlignmentFile(str(bam_path), "rb")
    contigs = [sq["SN"] for sq in bam.header.to_dict().get("SQ", [])]
    bam.close()
    return any(c.startswith("chr") for c in contigs[:10])


# ─────────────────────────────────────────────────────────────────────────────
# Region BED writer (for modkit --include-bed)
# ─────────────────────────────────────────────────────────────────────────────

def _write_region_bed(genome: str, out_path: Path, use_chr: bool) -> None:
    """Write a BED file covering all DMR windows.

    Windows are padded so that a CpG on a boundary keeps both strands. Sites outside
    the region are dropped when the pileup is read.
    """
    with open(out_path, "w") as fh:
        for r in get_regions(genome):
            chrom = r.chrom if use_chr else r.chrom.removeprefix("chr")
            fh.write(f"{chrom}\t{max(0, r.start - _PAD)}\t{r.end + _PAD}\n")


# ─────────────────────────────────────────────────────────────────────────────
# modkit subprocess runner
# ─────────────────────────────────────────────────────────────────────────────

def _run_modkit(cmd: list[str], label: str, timeout: int = 300) -> bool:
    log.debug("modkit %s: %s", label, " ".join(cmd))
    try:
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
        if r.returncode != 0:
            log.warning("modkit %s exited %d\nstderr: %s", label, r.returncode, r.stderr[-1500:])
            return False
        return True
    except subprocess.TimeoutExpired:
        log.warning("modkit %s timed out after %ds", label, timeout)
        return False
    except Exception as exc:
        log.warning("modkit %s error: %s", label, exc)
        return False


# ─────────────────────────────────────────────────────────────────────────────
# modkit extraction
# ─────────────────────────────────────────────────────────────────────────────

def _extract_via_modkit(
    bam_path: Path,
    genome: str,
    min_coverage: int,
    call_threshold: float,
    fasta_path: Path,
) -> dict[str, dict[str, RegionMethylation]]:
    """Run modkit pileup over all regions, return per-region results."""
    from methreport.bed_reader import _load_bed, extract_region_from_bed

    mk = modkit_path()
    regions = get_regions(genome)
    use_chr = _bam_uses_chr_prefix(bam_path)
    has_hp = bam_has_hp_tags(bam_path, genome)

    with tempfile.TemporaryDirectory(prefix="methreport_") as tmp:
        tmpdir = Path(tmp)
        region_bed = tmpdir / "regions.bed"
        _write_region_bed(genome, region_bed, use_chr=use_chr)

        # Shared flags
        base = [
            "--filter-threshold", str(call_threshold),
            "--combine-strands",   # merge + / − strand CpG calls
            "--cpg",               # restrict to CpG dinucleotides
            "--ref", str(fasta_path),
            "--include-bed", str(region_bed),
        ]
        # modkit 0.6 requires --modified-bases with --cpg, and replaced --partition-tag
        # with --phased.
        if (modkit_version() or ()) >= (0, 6, 0):
            base += ["--modified-bases", "5mC", "5hmC"]
            split_args, hp_names = ["--phased"], ("hp1.bedmethyl", "hp2.bedmethyl")
        else:
            split_args, hp_names = ["--partition-tag", "HP"], ("1.bed", "2.bed")

        # ── Unphased ──
        unphased_bed = tmpdir / "unphased.bed"
        if not _run_modkit([mk, "pileup", str(bam_path), str(unphased_bed), *base], "unphased pileup"):
            raise RuntimeError("modkit pileup failed; the message from modkit is above")
        unphased_df = _load_bed(unphased_bed)
        log.info("modkit unphased: %d 5mC sites across all regions", len(unphased_df))

        # ── Phased ──
        empty_df = pd.DataFrame(columns=["chrom", "position", "n_valid_cov", "pct_modified"])
        hp1_df, hp2_df = empty_df.copy(), empty_df.copy()

        if has_hp:
            hp_dir = tmpdir / "hp"
            cmd = [mk, "pileup", str(bam_path), str(hp_dir), *split_args, *base]
            if not _run_modkit(cmd, "phased pileup"):
                raise RuntimeError("modkit phased pileup failed; the message from modkit is above")
            # A haplotype with no reads leaves an empty file, or none
            hp1_df, hp2_df = (
                _load_bed(path) if path.exists() and path.stat().st_size else empty_df.copy()
                for path in (hp_dir / name for name in hp_names)
            )
            log.info("modkit HP1: %d sites, HP2: %d sites", len(hp1_df), len(hp2_df))
        else:
            log.info("No HP tags detected — skipping phased pileup")

        # ── Build result dict ──
        results: dict[str, dict[str, RegionMethylation]] = {}
        for region in regions:
            results[region.name] = {
                "unphased": extract_region_from_bed(unphased_df, region, "unphased", min_coverage),
                "hp1":      extract_region_from_bed(hp1_df,     region, "hp1",      min_coverage),
                "hp2":      extract_region_from_bed(hp2_df,     region, "hp2",      min_coverage),
            }
    return results


# ─────────────────────────────────────────────────────────────────────────────
# Internal parser
# ─────────────────────────────────────────────────────────────────────────────

def _extract_via_pysam(
    bam_path: Path,
    genome: str,
    min_coverage: int,
    call_threshold: float,
) -> dict[str, dict[str, RegionMethylation]]:
    """Count CpG calls per region and haplotype from the MM/ML tags."""
    regions = get_regions(genome)
    results: dict[str, dict[str, RegionMethylation]] = {
        r.name: _empty_result(r) for r in regions
    }

    # counts[region_name][haplotype][position] = [n_total, n_methyl]
    Counts = dict[str, dict[str, dict[int, list[int]]]]
    counts: Counts = {
        r.name: {"unphased": {}, "hp1": {}, "hp2": {}}
        for r in regions
    }

    bam = pysam.AlignmentFile(str(bam_path), "rb")

    for region in regions:
        chrom = _bam_contig(bam, region.chrom)
        if chrom is None:
            log.warning("Contig %s not in BAM, skipping %s", region.chrom, region.name)
            continue

        try:
            reads = bam.fetch(chrom, region.start, region.end)
        except ValueError as exc:
            log.warning("Could not fetch %s: %s", region.name, exc)
            continue

        n_reads = n_with_mods = 0
        for read in reads:
            if (read.is_unmapped or read.is_secondary or read.is_supplementary
                    or read.is_duplicate or read.is_qcfail):
                continue
            n_reads += 1

            hp = "unphased"
            if read.has_tag("HP"):
                v = int(read.get_tag("HP"))
                hp = "hp1" if v == 1 else "hp2" if v == 2 else "unphased"

            mod_calls = cpg_calls(read, call_threshold)
            if not mod_calls:
                continue
            n_with_mods += 1

            for ref_pos, is_methyl in mod_calls.items():
                if not (region.start <= ref_pos < region.end):
                    continue

                targets = ["unphased"] if hp == "unphased" else ["unphased", hp]
                for h in targets:
                    c = counts[region.name][h]
                    if ref_pos not in c:
                        c[ref_pos] = [0, 0]
                    c[ref_pos][0] += 1
                    c[ref_pos][1] += int(is_methyl)

        if n_reads > 0:
            log.debug(
                "%s: %d reads, %d with mods (%.0f%%)",
                region.name, n_reads, n_with_mods, 100 * n_with_mods / n_reads,
            )

    bam.close()

    for region in regions:
        for hp in ("unphased", "hp1", "hp2"):
            sites = [
                CpGSite(chrom=region.chrom, position=pos,
                        n_total=c[0], n_methyl=c[1])
                for pos, c in sorted(counts[region.name][hp].items())
                if c[0] >= min_coverage
            ]
            results[region.name][hp] = RegionMethylation(
                region=region, haplotype=hp, sites=sites
            )

    return results


# ─────────────────────────────────────────────────────────────────────────────
# Public entry point
# ─────────────────────────────────────────────────────────────────────────────

def extract_from_bam(
    bam_path: Path | str,
    genome: str,
    min_coverage: int,
    call_threshold: float,
    fasta_path: Path | str | None = None,
) -> dict[str, dict[str, RegionMethylation]]:
    """Extract per-region methylation from a (phased) modbam file.

    Uses modkit when fasta_path is given and modkit is on PATH, else the internal parser.
    A modkit failure is raised, not hidden by switching to the parser.

    Returns {region_name: {"unphased": RegionMethylation, "hp1": ..., "hp2": ...}}
    """
    bam_path = Path(bam_path)
    if fasta_path is not None and modkit_available():
        log.info("Extracting with modkit %s", ".".join(map(str, modkit_version())))
        return _extract_via_modkit(
            bam_path, genome, min_coverage, call_threshold, Path(fasta_path))

    if fasta_path is not None:
        log.warning("modkit %s or later was not found on PATH",
                    ".".join(map(str, MODKIT_MIN_VERSION)))
    log.info("Extracting with the internal MM/ML parser")
    return _extract_via_pysam(bam_path, genome, min_coverage, call_threshold)
