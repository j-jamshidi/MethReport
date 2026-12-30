"""Counts read from a modBAM match the simulated truth, through either route."""

import dataclasses

import pytest
from simulated_modbam import write_modbam
from typer.testing import CliRunner

from methreport import modbam_pileup, regions
from methreport.cli import app

needs_modkit = pytest.mark.skipif(not modbam_pileup.modkit_available(), reason="modkit not on PATH")


@pytest.fixture
def small_regions(monkeypatch):
    """Two regions moved inside the simulated reference."""
    small = [dataclasses.replace(r, start=1500, end=4500) for r in regions.HG38_REGIONS
             if r.name in ("PLAGL1_alt_TSS_DMR", "MEG8_Int2_DMR")]
    monkeypatch.setitem(regions.REGIONS, "hg38", small)
    return small


def assert_matches(results, truth, wanted):
    for region in wanted:
        for hp in ("unphased", "hp1", "hp2"):
            expected = {pos: tuple(n) for (chrom, key, pos), n in truth.items()
                        if (chrom, key) == (region.chrom, hp) and region.start <= pos < region.end}
            found = {s.position: (s.n_total, s.n_methyl) for s in results[region.name][hp].sites}
            assert len(found) > 50
            assert found == expected, (region.name, hp)


@pytest.mark.parametrize("options", [
    {}, {"mode": "."}, {"combined": True}, {"untagged_first": 2100}], ids=str)
def test_internal_parser(tmp_path, small_regions, options):
    bam, _, truth = write_modbam(tmp_path, [r.chrom for r in small_regions], **options)
    results = modbam_pileup.extract_from_bam(bam, "hg38", 1, 0.5)
    assert_matches(results, truth, small_regions)


@needs_modkit
@pytest.mark.parametrize("options", [{}, {"mode": "."}, {"untagged_first": 2100}], ids=str)
def test_modkit(tmp_path, small_regions, options):
    bam, fasta, truth = write_modbam(tmp_path, [r.chrom for r in small_regions], **options)
    results = modbam_pileup.extract_from_bam(bam, "hg38", 1, 0.5, fasta)
    assert_matches(results, truth, small_regions)


@needs_modkit
def test_modkit_failure_is_raised(tmp_path, small_regions):
    bam, _, _ = write_modbam(tmp_path, [r.chrom for r in small_regions])
    with pytest.raises(RuntimeError, match="modkit"):
        modbam_pileup.extract_from_bam(bam, "hg38", 1, 0.5, tmp_path / "absent.fa")


def test_contigs_without_chr_prefix(tmp_path, small_regions):
    bam, _, truth = write_modbam(tmp_path, [r.chrom.removeprefix("chr") for r in small_regions])
    truth = {(f"chr{c}", hp, pos): n for (c, hp, pos), n in truth.items()}
    assert_matches(modbam_pileup.extract_from_bam(bam, "hg38", 1, 0.5), truth, small_regions)


def test_low_confidence_calls_are_left_out(tmp_path, small_regions):
    bam, _, _ = write_modbam(tmp_path, [r.chrom for r in small_regions])
    results = modbam_pileup.extract_from_bam(bam, "hg38", 1, 0.999)
    assert all(r["unphased"].n_cpg == 0 for r in results.values())


def test_batch_refuses_two_bams_with_one_name(tmp_path):
    bams = []
    for folder in ("a", "b"):
        (tmp_path / folder).mkdir()
        bams.append(write_modbam(tmp_path / folder, ["chr6"], n_reads=2)[0])
    listing = tmp_path / "list.txt"
    listing.write_text("\n".join(map(str, bams)))
    result = CliRunner().invoke(app, ["run", "--list", str(listing), "--out", str(tmp_path / "o")])
    assert result.exit_code == 1
    assert "overwrite" in result.output
