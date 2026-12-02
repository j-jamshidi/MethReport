# MethReport

**Methylation analysis of imprinting-disorder DMRs from Oxford Nanopore data**

MethReport measures CpG methylation at 15 differentially methylated regions (DMRs)
associated with imprinting disorders, and judges each region by two independent lines of
evidence: a z-score against a per-position control cohort, and the allelic asymmetry
between the two haplotypes. It writes a per-region summary table, a per-CpG table and
IGV tracks.

It is the analysis step of the optional imprinting module of the
[R2 ONT pipeline](https://github.com/j-jamshidi/R2_ONT_pipeline) (`--imprinting`). This
README describes the tool as R2 runs it; R2's own documentation
(`docs/pipeline_description.md`, section 5.12) is the reference for the module.

**No control data is held in this repository or shipped with the package.** A control
cohort built from clinical samples is patient-derived data; it is kept as reference data
on the analysis machine and passed in at run time with `--controls`.

---

## How R2 uses MethReport

R2 installs MethReport from a pinned tag in a container and runs four steps:

| Step | What it does | Tool |
|---|---|---|
| `IMPRINTING_REGIONS` | Writes the DMR interval list (padded by 100 bp) from `methreport.regions.get_regions("hg38")`, so the pileup cannot drift from the regions analysed | MethReport (Python API) |
| `IMPRINTING_PILEUP` | Two `modkit pileup` runs over those intervals on the haplotagged BAM: one unphased, one partitioned by `HP` | modkit |
| `IMPRINTING_ANALYSIS` | `methreport run --bed ... --controls ... --require-controls` | MethReport |
| `IMPRINTING_REPORT` | Builds R2's own self-contained HTML report from the summary and per-CpG tables. The clinical wording comes from R2's controlled `assets/imprinting_conditions.json`, not from this package | R2 |

From MethReport R2 keeps `<sample>_summary.tsv`, `<sample>_cpg_methylation.tsv` and
the three BED tracks. MethReport's own interactive HTML page is not used: it loads Plotly
and webfonts from a CDN, so it does not render offline. `--no-html` skips it.

The equivalent commands, outside the pipeline:

```bash
# Interval list for the pileup
python - <<'EOF'
from methreport.regions import get_regions
with open("dmr_regions.bed3", "w") as bed:
    for r in get_regions("hg38"):
        bed.write(f"{r.chrom}\t{max(0, r.start - 100)}\t{r.end + 100}\n")
EOF

# Pileup: unphased, then partitioned by haplotype tag.
# --combine-mods is left out on purpose: the cohort is counted as pure 5mC (code m),
# and 5mC + 5hmC together (code C) reads a few percentage points higher.
modkit pileup sample.haplotagged.bam sample.combined.bedmethyl \
    --include-bed dmr_regions.bed3 --filter-threshold 0.5 \
    --cpg --combine-strands --ref GRCh38.fa
modkit pileup sample.haplotagged.bam hp_split \
    --include-bed dmr_regions.bed3 --filter-threshold 0.5 \
    --cpg --combine-strands --partition-tag HP --ref GRCh38.fa
# hp_split/1.bed and hp_split/2.bed are the two haplotypes

# Analysis
methreport run \
    --bed sample.combined.bedmethyl \
    --bed-hp1 hp_split/1.bed --bed-hp2 hp_split/2.bed \
    --ref hg38 --sample SAMPLE --min-cov 5 \
    --controls /path/to/ref/methreport/controls_hg38.tsv --require-controls \
    --no-html --out results/
```

`--min-cov` must match the minimum coverage the control cohort was built with. With
BEDMethyl input the modification-call threshold is applied by modkit
(`--filter-threshold`); `--call-threshold` only affects `--bam` input.

---

## Regions

15 DMRs, defined for hg38 (GRCh38) and T2T-CHM13v2.0. R2 runs on hg38.

| Condition group | DMRs |
|---|---|
| TNDM | PLAGL1:alt-TSS-DMR |
| SRS | GRB10:alt-TSS-DMR, MEST:alt-TSS-DMR, H19/IGF2:IG-DMR |
| BWS | H19/IGF2:IG-DMR, KCNQ1OT1:TSS-DMR |
| Kagami-Ogata / Temple | DLK1/MEG3:IG-DMR, MEG3:TSS-DMR, MEG8:Int2-DMR |
| Prader-Willi / Angelman | MAGEL2:TSS-DMR, SNURF:TSS-DMR |
| MLID | PEG3:TSS-DMR |
| PHP | GNAS-NESP:TSS-DMR, GNAS-AS1:TSS-DMR, GNASXL:Ex1-DMR, GNAS A/B:TSS-DMR |

H19/IGF2:IG-DMR is marked unreliable because of long-read mismapping, and is never
flagged. `methreport list-regions --ref hg38` prints the coordinates. The parental
allele methylated at each DMR, with sources, is in `docs/direction_truth_table.tsv` and
`docs/direction_review.md`; R2's report wording is checked against the same table.

---

## How a region is judged

- **Controls.** Per-CpG z-scores against the cohort's mean and SD, using only positions
  the controls show as imprinted (40-60%). A mean z beyond ±2 over at least 3
  informative CpGs flags LOW or HIGH.
- **Allelic asymmetry.** With at least 5 CpGs per haplotype, one haplotype ≥65% and the
  other ≤35% is the normal imprinted pattern; both ≥65% is HIGH, both ≤35% is LOW.
- **Combination.** Where the two disagree, the abnormal result is carried through and the
  disagreement recorded. `confidence` says what the call rests on: `concordant`,
  `discordant`, `controls only`, `asymmetry only`, `fixed threshold` or `none`.

---

## Installation

R2 installs a pinned tag. To do the same:

```bash
git clone --depth 1 --branch <tag> https://github.com/j-jamshidi/MethReport.git
cd MethReport
pip install .            # or: pip install -e ".[dev]" for development
```

Requires Python ≥ 3.10. modkit is needed to make the BEDMethyl input.

---

## Options

```
methreport run [OPTIONS]

Input (choose one):
  --bed PATH          modkit BEDMethyl, unphased (recommended; what R2 uses)
  --bed-hp1 PATH      modkit BEDMethyl for haplotype 1 (with --bed)
  --bed-hp2 PATH      modkit BEDMethyl for haplotype 2 (with --bed)
  --bam PATH          Indexed modbam file (BAM with MM/ML tags, HP tags if phased)
  --list PATH         Text file of BAM paths, one per line, for batch analysis

Options:
  --ref  -r TEXT      Reference genome: 'hg38' or 't2t'  [default: hg38]
  --out  -o PATH      Output directory  [default: methreport_output]
  --sample -s TEXT    Sample identifier (default: input filename)
  --controls -c PATH  Control cohort TSV/XLSX; the only source of controls
  --require-controls  Fail if no controls are loaded, instead of judging by
                      allelic asymmetry alone (R2 always sets this)
  --min-cov INT       Minimum CpG coverage  [default: 5]
  --call-threshold    MM/ML probability threshold, --bam only  [default: 0.5]
  --no-html           Skip the interactive HTML page
  --no-bed-tracks     Skip BED track output
  --no-tsv            Skip TSV export
  --verbose -v        Debug logging
```

`--bed` is preferred over `--bam`. Parsing MM/ML tags directly merges strands less
accurately than modkit: on a 30x phased HG002 BAM, mean methylation read 5-17 percentage
points lower through `--bam`, and per-haplotype evidence was available for 6 of 14
regions against 10 of 14 through `--bed`.

Other commands:

```bash
methreport validate sample.bam          # check a BAM carries MM/ML tags
methreport list-regions --ref hg38      # list the DMRs
methreport controls build ...           # pool per-sample tables into a cohort (below)
```

---

## Output Files

| File | Used by R2 | Description |
|---|---|---|
| `<sample>_summary.tsv` | yes | One row per region (columns below) |
| `<sample>_cpg_methylation.tsv` | yes | Per-CpG values: `region`, `haplotype` (unphased, hp1, hp2), `chrom`, `position`, `n_total`, `n_methyl`, `methylation_pct` |
| `<sample>_unphased.bed`, `_hp1.bed`, `_hp2.bed` | yes | IGV tracks, coloured by methylation |
| `<sample>_methreport.html` | no | Interactive page; needs network access to render. Skipped with `--no-html` |

Summary columns: `region`, `disorder`, `chrom`, `start`, `end`, `n_cpg`,
`n_informative_cpg`, `mean_coverage`, `mean_coverage_hp1`, `mean_coverage_hp2`,
`methylation_pct`, `methylation_pct_hp1`, `methylation_pct_hp2`, `z_score`, `flag`,
`flag_controls`, `flag_asymmetry`, `hp_delta`, `confidence`, `evidence`, `unreliable`,
`unreliable_reason`.

HP1 and HP2 are arbitrary haplotype labels and do not identify the parent of origin.

---

## Controls

No control file is held in this repository or shipped with the package, and the package
never looks for one: the file given with `--controls` is the only source.
`tests/test_no_control_data.py` fails if a control-like data file is committed, and
`.gitignore` excludes them. In R2 the cohort and its provenance file sit under the
pipeline's reference directory (`--imprinting_controls`, `--imprinting_provenance`).

Two schemas are accepted and detected by column name:

```
long        region_name  position  sample_id  methylation_pct
aggregated  region_name  position  mean  sd  [n_controls]
```

A long-form cohort is reduced to per-position mean, SD and count on load, so the two give
identical reference ranges. Keep the long form in the laboratory, since only it can be
extended sample by sample; if a cohort ever has to be shared, share the aggregated form.

### Building a cohort

Run each control sample through the same pileup and `methreport run` as a test sample,
then pool the per-CpG tables (unphased rows only) into the long schema with a provenance
record:

```bash
methreport controls build results/*/*_cpg_methylation.tsv \
    --ref hg38 --out controls_hg38.tsv \
    --mod-code 5mC --basecaller-model <model> --pipeline-version <version>
```

The provenance file (`controls_hg38.provenance.json`) lists the samples, the modification
counted, the basecaller and pipeline versions, and the number of controls at each
position. Write both files to the reference directory, not to this repository. A cohort is
only comparable with samples basecalled, piled up and counted the same way (same
modification code, same `--min-cov`).

---

## Release Notes

### 0.4.0

Aligns the tool and this README with how the R2 pipeline runs it, and removes every route
by which control data could enter the package.

- Controls come only from `--controls`. The package no longer looks for a bundled control
  file in `methreport/data/`; `--replace-controls` is accepted but has no effect, so
  existing command lines still parse. Results are unchanged for any run that supplied
  its cohort with `--controls`, which is how R2 runs it.
- `scripts/convert_controls.py`, which converted a published third-party control set, is
  removed. R2 does not use published controls.
- `.gitignore` no longer makes exceptions for data in `methreport/data/`, and excludes
  spreadsheet and provenance files. `tests/test_no_control_data.py` fails if a control-like
  data file is tracked.
- New `--no-html` option skips the interactive page, which loads its libraries from a CDN.
  Default behaviour is unchanged.
- `--ref` now defaults to `hg38`, the build R2 uses. R2 passes `--ref` explicitly, so its
  runs are unaffected.
- A warning is logged when a BEDMethyl file uses modification code `C` (5mC and 5hmC
  combined), which does not compare with a cohort counted as pure 5mC.
- README rewritten around the R2 workflow, outputs and summary columns.

No change to region coordinates, thresholds or flagging logic.

### 0.3.2

Packaging correction. The 0.3.1 tag was published without
`docs/direction_truth_table.tsv`, because the repository ignores `*.tsv` to keep
control cohorts out and the file was caught by that rule; its tests therefore
could not run from a clean clone. 0.3.2 adds the file (with a narrow exception to
the rule) and changes nothing else. Use 0.3.2 rather than 0.3.1.

### 0.3.1

Correction to the clinical wording in the report. In 0.3.0 the explanatory text
for the Prader-Willi / Angelman entry had the direction inverted: it described
hypomethylation at SNURF:TSS-DMR and MAGEL2:TSS-DMR as Prader-Willi syndrome and
hypermethylation as Angelman syndrome. Both DMRs are methylated on the maternal
allele, so hypermethylation indicates Prader-Willi syndrome and hypomethylation
indicates Angelman syndrome. The numeric LOW/HIGH flags were not affected; only
the text shown beside them was.

A review of every disorder entry found further errors, also corrected:

- Silver-Russell syndrome: GRB10:alt-TSS-DMR and MEST:alt-TSS-DMR are maternally
  methylated, so upd(7)mat gives hypermethylation, not hypomethylation.
- Kagami-Ogata / Temple syndrome: MEG8:Int2-DMR is maternally methylated and moves
  opposite to the DLK1/MEG3:IG-DMR and MEG3:TSS-DMR; MEG8 is a maternally expressed gene.
- PHP: the PHP1B pattern arises with paternal (not maternal) UPD of 20q, and
  methylation at GNAS-NESP:TSS-DMR increases (it does not decrease).
- `expected_methylation` labels for GRB10:alt-TSS-DMR, MEG8:Int2-DMR and
  GNAS A/B:TSS-DMR were changed to "maternal". This field is not used by the
  flagging logic.

Coordinates, region names and flagging logic are unchanged. The description of
each condition is printed in every report, flagged or not, so every report
produced by 0.3.0 carries the wrong wording for the affected entries and should be
reviewed. The evidence for each statement is in
`docs/direction_review.md`, and the allele and direction for each DMR is recorded in
`docs/direction_truth_table.tsv`, which `tests/test_direction_truth_table.py` checks
against the report text and region labels.

---

## Data Source

Region coordinates derived from
[NanoImprint](https://github.com/carolinehey/NanoImprint) by Caroline Hey. No control
data from NanoImprint or any other source is included.

---

## License

MIT
