# Control data

This directory holds no control data, and the package never reads controls from it.
A cohort built from clinical samples is patient-derived data and does not belong in a
code repository or a published image. `tests/test_no_control_data.py` fails if a control
file is added here or anywhere else in the repository.

Supply the cohort at run time with `--controls`, in either accepted schema:

    long        region_name  position  sample_id  methylation_pct
    aggregated  region_name  position  mean  sd  [n_controls]

Add `--require-controls` for diagnostic runs, so that a missing or mistyped path is an
error. Without controls, `z_score_flag` has nothing to compare against. A region is then
judged on the allelic asymmetry between the two haplotypes where haplotype files are given
(`confidence` = `asymmetry only`), on the fixed 20%/80% thresholds applied to the unphased
mean where they are not (`fixed threshold`), and not at all where nothing is measurable
(`none`). See the Controls section of the top-level README for how a
cohort is built.
