"""The interface other pipelines call. A failure here means a breaking change."""

import csv

import pytest
from typer.testing import CliRunner

from methreport import __version__
from methreport.cli import app
from methreport.regions import get_regions

runner = CliRunner()
REGION = get_regions("hg38")[0]

SUMMARY = ["region", "disorder", "chrom", "start", "end", "n_cpg", "n_informative_cpg",
           "mean_coverage", "mean_coverage_hp1", "mean_coverage_hp2", "methylation_pct",
           "methylation_pct_hp1", "methylation_pct_hp2", "z_score", "flag", "flag_controls",
           "flag_asymmetry", "hp_delta", "confidence", "evidence", "unreliable",
           "unreliable_reason"]
CPG = ["region", "haplotype", "chrom", "position", "n_total", "n_methyl", "methylation_pct"]


def pileup(path, pct, sep="\t", strand=".", region=REGION):
    with open(path, "w") as out:
        for i in range(10):
            pos, n = region.start + 20 * i, round(0.4 * pct)
            out.write("\t".join(map(str, [region.chrom, pos, pos + 1, "m", 40, strand, pos, pos + 1,
                                          "255,0,0", 40])))
            out.write(sep + sep.join(map(str, [f"{pct:.2f}", n, 40 - n, 0, 0, 0, 0, 0])) + "\n")
    return str(path)


def controls(path, offset=0):
    with open(path, "w") as out:
        out.write("region_name\tposition\tmean\tsd\n")
        for i in range(10):
            out.write(f"{REGION.name}\t{REGION.start + 20 * i + offset}\t50\t5\n")
    return str(path)


def run(tmp_path, *extra, pct=50, **kw):
    return runner.invoke(app, ["run", "--bed", pileup(tmp_path / "c.bed", pct, **kw), "--ref", "hg38",
                               "--sample", "S1", "--out", str(tmp_path / "out"), *extra])


def rows(path):
    with open(path) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_full_command_and_outputs(tmp_path):
    result = run(tmp_path,
                 "--bed-hp1", pileup(tmp_path / "1.bed", 95), "--bed-hp2", pileup(tmp_path / "2.bed", 5),
                 "--min-cov", "5", "--call-threshold", "0.5",
                 "--controls", controls(tmp_path / "k.tsv"), "--require-controls")
    assert result.exit_code == 0, result.output
    out = tmp_path / "out"
    assert {p.name for p in out.iterdir()} == {
        "S1_summary.tsv", "S1_cpg_methylation.tsv", "S1_unphased.bed", "S1_hp1.bed", "S1_hp2.bed",
        "S1_methreport.html"}
    summary, cpg = rows(out / "S1_summary.tsv"), rows(out / "S1_cpg_methylation.tsv")
    assert list(summary[0]) == SUMMARY
    assert list(cpg[0]) == CPG
    assert len(summary) == 15
    assert (summary[0]["flag"], summary[0]["confidence"]) == ("NORMAL", "concordant")
    assert {r["haplotype"] for r in cpg} == {"unphased", "hp1", "hp2"}


def test_region_attributes():
    for name in ("name", "label", "chrom", "start", "end", "disorder", "expected_methylation",
                 "unreliable"):
        assert hasattr(REGION, name)


def test_version():
    result = runner.invoke(app, ["--version"])
    assert result.exit_code == 0
    assert __version__ in result.output


def test_controls_for_another_genome_are_refused(tmp_path):
    result = run(tmp_path, "--controls", controls(tmp_path / "k.tsv", offset=10**7),
                 "--require-controls")
    assert result.exit_code == 1
    assert "another genome" in " ".join(result.output.split())


def test_space_delimited_pileup(tmp_path):
    assert run(tmp_path, "--no-html", sep=" ").exit_code == 0
    assert rows(tmp_path / "out" / "S1_summary.tsv")[0]["methylation_pct"] == "50.0"


def test_uncombined_strands_give_a_warning(tmp_path, caplog):
    run(tmp_path, "--no-html", strand="-")
    assert "strands are not combined" in caplog.text


@pytest.mark.parametrize("pct, region, says, never", [
    (50, REGION, "No abnormal methylation in the 1 of 15 regions assessed", "Abnormal methylation detected"),
    (95, REGION, "Abnormal methylation detected at 1 region", "No regions flagged"),
    (50, next(r for r in get_regions("hg38") if r.unreliable), "No region could be assessed",
     "No abnormal methylation"),
])
def test_page_does_not_call_unassessed_regions_normal(tmp_path, pct, region, says, never):
    assert run(tmp_path, pct=pct, region=region).exit_code == 0
    html = (tmp_path / "out" / "S1_methreport.html").read_text()
    assert says in html
    assert never not in html
    assert "No result (no data at the required coverage)" in html
    assert "All regions" not in html


def test_page_escapes_the_sample_name(tmp_path):
    run(tmp_path, "--sample", "a<b>")
    assert "a<b>" not in (tmp_path / "out" / "a<b>_methreport.html").read_text()
