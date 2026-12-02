"""--no-html writes the tables and tracks and leaves out the interactive page."""

from typer.testing import CliRunner

from methreport.cli import app
from methreport.regions import get_regions

runner = CliRunner()


def _bedmethyl(path, region, pct, n=10, cov=30):
    lines = []
    for i in range(n):
        pos = region.start + 10 * i
        lines.append("\t".join(map(str, [
            region.chrom, pos, pos + 1, "m", cov, ".", pos, pos + 1, "255,0,0",
            cov, f"{pct:.2f}", int(cov * pct / 100), cov - int(cov * pct / 100),
            0, 0, 0, 0, 0])))
    path.write_text("\n".join(lines) + "\n")


def test_no_html_skips_the_page_only(tmp_path):
    region = get_regions("hg38")[0]
    bed = tmp_path / "s.combined.bed"
    _bedmethyl(bed, region, 50.0)
    out = tmp_path / "out"

    result = runner.invoke(app, [
        "run", "--bed", str(bed), "--ref", "hg38", "--sample", "S1",
        "--out", str(out), "--no-html",
    ])

    assert result.exit_code == 0, result.output
    assert (out / "S1_summary.tsv").exists()
    assert (out / "S1_cpg_methylation.tsv").exists()
    assert (out / "S1_unphased.bed").exists()
    assert not (out / "S1_methreport.html").exists()


def test_html_is_still_written_by_default(tmp_path):
    region = get_regions("hg38")[0]
    bed = tmp_path / "s.combined.bed"
    _bedmethyl(bed, region, 50.0)
    out = tmp_path / "out"

    result = runner.invoke(app, [
        "run", "--bed", str(bed), "--sample", "S1", "--out", str(out),
    ])

    assert result.exit_code == 0, result.output
    assert (out / "S1_methreport.html").exists()
