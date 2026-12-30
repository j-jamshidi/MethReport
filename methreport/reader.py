"""Per-CpG and per-region methylation records, and the MM/ML tag parser.

The SAM optional fields specification (SAMtags, section 1.7) encodes modified bases as
delta-encoded positions in the MM tag and probabilities in the ML tag.
"""

from __future__ import annotations

import logging
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Literal

import numpy as np
import pandas as pd
import pysam

from methreport.regions import DMRegion

log = logging.getLogger(__name__)

Haplotype = Literal["unphased", "hp1", "hp2"]

# Minimum probability for a base modification call to be counted
DEFAULT_CALL_THRESHOLD = 0.5
# Minimum reads covering a CpG to include it in analysis
DEFAULT_MIN_COVERAGE = 5


@dataclass
class CpGSite:
    chrom: str
    position: int       # 0-based genomic position of the C in CpG
    n_total: int = 0
    n_methyl: int = 0

    @property
    def methylation_pct(self) -> float:
        if self.n_total == 0:
            return float("nan")
        return 100.0 * self.n_methyl / self.n_total


@dataclass
class RegionMethylation:
    region: DMRegion
    haplotype: Haplotype
    sites: list[CpGSite] = field(default_factory=list)

    @property
    def mean_coverage(self) -> float:
        if not self.sites:
            return 0.0
        return float(np.mean([s.n_total for s in self.sites]))

    @property
    def mean_methylation_pct(self) -> float:
        vals = [s.methylation_pct for s in self.sites if not np.isnan(s.methylation_pct)]
        if not vals:
            return float("nan")
        return float(np.mean(vals))

    @property
    def n_cpg(self) -> int:
        return len(self.sites)

    def to_dataframe(self) -> pd.DataFrame:
        if not self.sites:
            return pd.DataFrame(columns=["chrom", "position", "n_total", "n_methyl", "methylation_pct"])
        rows = [
            {
                "chrom": s.chrom,
                "position": s.position,
                "n_total": s.n_total,
                "n_methyl": s.n_methyl,
                "methylation_pct": s.methylation_pct,
            }
            for s in self.sites
        ]
        return pd.DataFrame(rows)


_MM_HEADER = re.compile(r"^([ACGTUN])([+-])([a-z]+|\d+)([.?]?)$")
_5MC_CODES = ("m", "27551")   # single-letter and ChEBI codes for 5mC


def cpg_calls(read: pysam.AlignedSegment, call_threshold: float) -> dict[int, bool]:
    """Return {position: is_5mC} for the CpG calls on one read.

    Positions are the 0-based reference position of the forward-strand C, so the
    two strands of a CpG share one key. MM tags count bases along the read as it was
    sequenced; for a reverse-strand alignment that is the reverse complement of the
    stored sequence.

    Each call goes to the most probable state (5mC, another modification or
    unmodified) and is left out when that probability is below call_threshold, as
    modkit does. Returns an empty dict if the tags are absent or malformed.
    """
    seq = read.get_forward_sequence()
    if seq is None or not read.has_tag("MM") or not read.has_tag("ML"):
        return {}
    if read.has_tag("MN") and read.get_tag("MN") != len(seq):
        return {}   # sequence was trimmed after the tags were written

    ml = read.get_tag("ML")
    cytosines = [i for i, base in enumerate(seq) if base == "C"]
    probs: dict[int, dict[str, float]] = {}
    implicit = False    # bases left out of the tag count as unmodified
    offset = 0
    for entry in read.get_tag("MM").split(";"):
        if not entry:
            continue
        header, *deltas = entry.split(",")
        match = _MM_HEADER.match(header)
        if match is None:
            return {}
        base, strand, code, mode = match.groups()
        codes = [code] if code.isdigit() else list(code)
        if base == "C" and strand == "+":
            implicit = implicit or mode != "?"
            index = -1
            for n, delta in enumerate(deltas):
                index += int(delta) + 1
                first = offset + n * len(codes)
                if index >= len(cytosines) or first + len(codes) > len(ml):
                    return {}
                at = probs.setdefault(cytosines[index], {})
                for k, c in enumerate(codes):
                    at[c] = (ml[first + k] + 0.5) / 256
        offset += len(deltas) * len(codes)

    to_reference = dict(read.get_aligned_pairs(matches_only=True))
    calls: dict[int, bool] = {}
    for i in cytosines if implicit else probs:
        if seq[i + 1:i + 2] != "G":
            continue
        states = dict(probs.get(i, {}))
        states["unmodified"] = 1.0 - sum(states.values())
        state = max(states, key=states.__getitem__)
        if states[state] < call_threshold:
            continue
        position = to_reference.get(len(seq) - 1 - i if read.is_reverse else i)
        if position is not None:
            calls[position - 1 if read.is_reverse else position] = state in _5MC_CODES
    return calls


def _empty_result(region: DMRegion) -> dict[Haplotype, RegionMethylation]:
    return {
        "unphased": RegionMethylation(region=region, haplotype="unphased"),
        "hp1": RegionMethylation(region=region, haplotype="hp1"),
        "hp2": RegionMethylation(region=region, haplotype="hp2"),
    }


def validate_bam(bam_path: Path | str) -> dict:
    """Return basic QC info about the BAM file."""
    bam_path = Path(bam_path)
    bam = pysam.AlignmentFile(str(bam_path), "rb")
    header = bam.header.to_dict()
    contigs = [sq["SN"] for sq in header.get("SQ", [])]
    has_mod_reads = False
    n_checked = 0
    for read in bam.fetch(until_eof=True):
        if read.is_unmapped:
            continue
        if read.has_tag("MM"):
            has_mod_reads = True
            break
        n_checked += 1
        if n_checked > 1000:
            break
    bam.close()
    return {
        "path": str(bam_path),
        "contigs": contigs[:10],
        "n_contigs": len(contigs),
        "has_mod_tags": has_mod_reads,
    }
