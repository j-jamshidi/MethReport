# MethReport

[![Tests](https://github.com/j-jamshidi/MethReport/actions/workflows/tests.yml/badge.svg)](https://github.com/j-jamshidi/MethReport/actions/workflows/tests.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

Methylation analysis of imprinting disorders from Oxford Nanopore (ONT) data.

MethReport measures CpG methylation at 15 differentially methylated regions (DMRs)
associated with imprinting disorders. It judges each region in two independent ways: a
z-score against a control cohort, and the difference in methylation between the two
haplotypes. It writes a summary table, a per-CpG table, IGV tracks and an HTML page.

**Intended use.** Results support interpretation by qualified staff and are not a diagnosis.
Validate the tool on your own data before clinical use.

**No control data is included.** A control cohort built from clinical samples is
patient-derived data. Keep it on the analysis machine and pass it in with `--controls`.

## Installation

Requires Python 3.10 or later.

```bash
pip install git+https://github.com/j-jamshidi/MethReport.git@<tag>
```

Tags are listed on the [Releases page](https://github.com/j-jamshidi/MethReport/releases).
[modkit](https://github.com/nanoporetech/modkit) is needed to make the pileup files.

## Quick start

**1. Write the DMR intervals**, padded by 100 bp so that no CpG is cut at a boundary:

```bash
python - <<'EOF'
from methreport.regions import get_regions
with open("dmr_regions.bed3", "w") as bed:
    for r in get_regions("hg38"):
        bed.write(f"{r.chrom}\t{max(0, r.start - 100)}\t{r.end + 100}\n")
EOF
```

**2. Run modkit twice on the haplotagged BAM**, once for all reads and once split by haplotype.
The options depend on the modkit version.

modkit 0.6:

```bash
modkit pileup sample.bam sample.bedmethyl \
    --include-bed dmr_regions.bed3 --filter-threshold 0.5 \
    --cpg --combine-strands --ref GRCh38.fa --modified-bases 5mC 5hmC
modkit pileup sample.bam hp_split --phased \
    --include-bed dmr_regions.bed3 --filter-threshold 0.5 \
    --cpg --combine-strands --ref GRCh38.fa --modified-bases 5mC 5hmC
# Haplotypes: hp_split/hp1.bedmethyl and hp_split/hp2.bedmethyl
```

modkit 0.5 and earlier:

```bash
modkit pileup sample.bam sample.bedmethyl \
    --include-bed dmr_regions.bed3 --filter-threshold 0.5 \
    --cpg --combine-strands --ref GRCh38.fa
modkit pileup sample.bam hp_split --partition-tag HP \
    --include-bed dmr_regions.bed3 --filter-threshold 0.5 \
    --cpg --combine-strands --ref GRCh38.fa
# Haplotypes: hp_split/1.bed and hp_split/2.bed
```

Do not add `--combine-mods` unless the controls were counted that way. It counts 5mC and 5hmC
together, which reads a few percentage points higher than 5mC alone.

**3. Run the analysis:**

```bash
methreport run \
    --bed sample.bedmethyl \
    --bed-hp1 hp_split/hp1.bedmethyl --bed-hp2 hp_split/hp2.bedmethyl \
    --ref hg38 --sample SAMPLE --min-cov 5 \
    --controls /path/to/controls_hg38.tsv --require-controls \
    --out results/
```

`--min-cov` must match the value used to build the control cohort. With `--require-controls`,
a missing cohort, or one for another genome, stops the run.

## Regions

15 DMRs, defined for hg38 (GRCh38) and T2T-CHM13v2.0.

| Condition group | DMRs |
|---|---|
| TNDM | PLAGL1:alt-TSS-DMR |
| SRS | GRB10:alt-TSS-DMR, MEST:alt-TSS-DMR, H19/IGF2:IG-DMR |
| BWS | H19/IGF2:IG-DMR, KCNQ1OT1:TSS-DMR |
| Kagami-Ogata / Temple | DLK1/MEG3:IG-DMR, MEG3:TSS-DMR, MEG8:Int2-DMR |
| Prader-Willi / Angelman | MAGEL2:TSS-DMR, SNURF:TSS-DMR |
| MLID | PEG3:TSS-DMR |
| PHP | GNAS-NESP:TSS-DMR, GNAS-AS1:TSS-DMR, GNASXL:Ex1-DMR, GNAS A/B:TSS-DMR |

H19/IGF2:IG-DMR is measured but never flagged, because long reads mismap there.
`methreport list-regions --ref hg38` prints the coordinates. The parental allele methylated at
each DMR is recorded with its sources in
[docs/direction_truth_table.tsv](docs/direction_truth_table.tsv) and
[docs/direction_review.md](docs/direction_review.md).

## How a region is judged

- **Controls.** Each CpG is compared with the cohort's mean and SD, using only positions where the
  controls average 40–60%. A mean z-score above 2 or below −2 is flagged HIGH or LOW. With only 1 or
  2 such positions, their mean methylation is compared with fixed limits (20% and 80%) and
  `z_score` is left empty.
- **Haplotypes.** This needs at least 5 CpGs on each haplotype. One haplotype at 65% or more and the
  other at 35% or less is the normal imprinted pattern. Both at 65% or more is HIGH, and both
  at 35% or less is LOW.
- **Combined result.** If the two disagree, the abnormal result is kept and the disagreement is
  recorded. If neither is available, fixed limits (20% and 80%) apply to the region's mean.

The `confidence` column says what each result rests on: `concordant`, `discordant`,
`controls only`, `asymmetry only`, `fixed threshold` or `none`.

## Output

| File | Contents |
|---|---|
| `<sample>_summary.tsv` | One row per region |
| `<sample>_cpg_methylation.tsv` | One row per CpG and haplotype (`unphased`, `hp1`, `hp2`) |
| `<sample>_unphased.bed`, `_hp1.bed`, `_hp2.bed` | IGV tracks, coloured by methylation |
| `<sample>_methreport.html` | Interactive page. It loads its chart library from the internet, so it does not display offline. |

Summary columns:

| Columns | Meaning |
|---|---|
| `region`, `disorder`, `chrom`, `start`, `end` | The DMR and its associated disorder |
| `n_cpg`, `n_informative_cpg` | CpGs measured, and CpGs compared with the controls |
| `mean_coverage`, `methylation_pct` | Mean coverage and methylation, also given with `_hp1` and `_hp2` |
| `z_score`, `flag_controls` | Mean z-score and the result from the controls alone |
| `hp_delta`, `flag_asymmetry` | Difference between haplotypes and the result from them alone |
| `flag`, `confidence`, `evidence` | Combined result and what it rests on |
| `unreliable`, `unreliable_reason` | Set for regions that are never flagged |

`flag` is `NORMAL`, `LOW`, `HIGH`, `NA` (no data) or `UNRELIABLE`. HP1 and HP2 are arbitrary
labels and do not identify the parent of origin.

## Reading a BAM directly

MethReport can also read a BAM with MM/ML tags, and HP tags if phased:

```bash
methreport run --bam sample.bam --fasta GRCh38.fa --ref hg38 --controls controls_hg38.tsv
methreport run --list bams.txt --fasta GRCh38.fa --ref hg38 --controls controls_hg38.tsv
```

With `--fasta` and modkit on `PATH`, modkit does the counting. Otherwise an internal parser does.
The parser finds CpGs in the read sequence instead of the reference, so counts can differ from modkit where
a read differs from the reference. Pileup files are still recommended, because they record
exactly what was analysed.

## Options

| Option | Default | Description |
|---|---|---|
| `--bed` | | modkit pileup of all reads |
| `--bed-hp1`, `--bed-hp2` | | modkit pileup of each haplotype, with `--bed` |
| `--bam` | | Indexed BAM with MM/ML tags |
| `--list` | | Text file of BAM paths, one per line |
| `--fasta` | | Indexed reference FASTA, with `--bam` or `--list` |
| `--ref` | `hg38` | Genome of the input: `hg38` or `t2t` |
| `--sample` | input file name | Sample name. Ignored with `--list`. |
| `--out` | `methreport_output` | Output directory |
| `--controls` | | Control cohort (TSV, CSV or Excel) |
| `--require-controls` | off | Stop if no usable controls are loaded |
| `--min-cov` | 5 | Minimum coverage per CpG |
| `--call-threshold` | 0.5 | Minimum call probability, with `--bam` or `--list` |
| `--no-html`, `--no-tsv`, `--no-bed-tracks` | off | Skip an output |
| `--verbose` | off | Show debug messages |

Give one of `--bed`, `--bam` or `--list`. Other commands are `methreport validate sample.bam`,
which checks a BAM for modification tags, and `methreport --version`.

## Controls

`--controls` is the only source of control data. Two layouts are accepted, recognised by their
column names:

| Layout | Columns |
|---|---|
| Long | `region_name`, `position`, `sample_id`, `methylation_pct` |
| Aggregated | `region_name`, `position`, `mean`, `sd`, and optionally `n_controls` |

Both give the same reference ranges. Keep the long form in the laboratory, because only it can be
extended. If a cohort must be shared, share the aggregated form.

### Building a cohort

Run each control sample through the same pileup and `methreport run`, without `--controls` and
`--require-controls`. Then combine the per-CpG tables:

```bash
methreport controls build results/*/*_cpg_methylation.tsv \
    --ref hg38 --out controls_hg38.tsv \
    --mod-code 5mC --basecaller-model <model> --pipeline-version <version>
```

This also writes `controls_hg38.provenance.json`, which records the samples, the modification
counted, the software versions and the number of controls at each position. Samples are
comparable with a cohort only if they were basecalled, counted and filtered in the same way.

## Development

```bash
git clone https://github.com/j-jamshidi/MethReport.git
cd MethReport
pip install -e ".[dev]"
ruff check .
pytest
```

Tests use simulated data. Those that run modkit are skipped if it is not on `PATH`.
`tests/test_interface.py` fixes the command line options and output columns that other
pipelines rely on, and `tests/test_no_control_data.py` fails if control data is committed.

Report problems through [GitHub issues](https://github.com/j-jamshidi/MethReport/issues).
Do not attach patient data or other identifiable genomic data.

## Citation

If you use MethReport, cite this repository and the version you ran. GitHub's
**Cite this repository** button gives the reference, taken from [CITATION.cff](CITATION.cff).

Region coordinates are derived from [NanoImprint](https://github.com/carolinehey/NanoImprint)
by Caroline Hey. No control data from NanoImprint or any other source is included.

## License

[MIT](LICENSE)
