# Amygdalar tau-PET signal and Braak staging

Analysis code for:

> Aumont E, et al., for the Alzheimer's Disease Neuroimaging Initiative. *Amygdalar tau-PET signal emerges early and opens PET-based Braak stage III: timing, staging and clinical correlates with [¹⁸F]MK-6240 and [¹⁸F]flortaucipir.* (preprint / journal reference to be added)

Cohorts: TRIAD ([¹⁸F]MK-6240) and ADNI ([¹⁸F]flortaucipir).

## Data

**No participant data are included.** TRIAD and ADNI data are available upon reasonable request and approval by the respective cohort administrators (TRIAD: triad.tnl-mcgill.com; ADNI: adni.loni.usc.edu).

`masks/` contains the regions of interest used in the study: the tau-PET Braak stage ROIs and the three amygdala subregions (see `masks/README.md`).

`data_synthetic/` contains a small **synthetic** dataset (randomly generated values, no real participants) with the same columns as the analysis tables, restricted to the variables used in the study. It lets the whole pipeline run end to end; its results are meaningless.

## Requirements

R ≥ 4.3 with: `data.table`, `mclust`, `pROC`, `effectsize`, `ggplot2`, `patchwork`, `mice`, `nlme`, `ragg`; optional: `openxlsx` or `writexl` (Excel export of the tables).
Python 3 with `numpy`, `nibabel` and `matplotlib` for `tools/figure_amygdala_masks.py` (Fig. S1 only).

## Running

```bash
Rscript run_all.R            # full pipeline on the synthetic data (DATA_MODE = "synthetic")
Rscript run_all.R 04 05      # only some scripts, pipeline order kept
```

To use real data, set `DATA_MODE <- "real"` and the two input paths in `R/00_config.R` (the only file to edit). `QUICK_TEST <- TRUE` shrinks the bootstraps for a fast test run.

Outputs: `output/` holds aggregate tables, figures (TIFF, 600 dpi) and logs. `derived/` holds participant-level intermediate files and should never be shared.

## Where each result comes from

| Manuscript item | Script(s) |
|---|---|
| Table 1 | `08_table1.R`, `27_publication_tables.R` |
| Figure 1 (regional tau by Braak stage), Figure 2 (amygdala subregions) | `04_stage_figures.R` |
| Figure 3 (event-based model, with lingual gyrus) | `17_event_based_model.R`, `20_ebm_lingual.R`, `18_figure_ebm.R` |
| Figure 4 (alternative staging) | `03_staging.R`, `15_staging_clinical_contrast.R`, `21_figure_alt_staging.R` |
| Figure 5 (regional associations, shared vs unique variance) | `05_associations.R`, `22_incremental_fit.R`, `25_figure_assembly.R` |
| Positivity thresholds (Gaussian mixtures) | `02_gmm_thresholds.R` |
| Region collinearity (r, VIF) | `28_roi_correlations.R` |
| Fig. S1 (subregion masks) | `tools/figure_amygdala_masks.py` with `masks/amygdala_subregions/` (needs the ADNI space template, not included) |
| Fig. S2 (smoothed [¹⁸F]MK-6240) and sensitivity sets | `07_supplementary.R` |
| Fig. S3 (clinical measures by stage) | `15_staging_clinical_contrast.R` |
| Fig. S4 (subregions and clinical measures) | `05_associations.R` |
| Tables S1–S3 | `27_publication_tables.R` |

`01_prepare.R` builds the analysis samples and the memory composite (multiple imputation). Scripts 10, 11, 12, 14, 19, 24 and 26 are internal checks and sensitivity analyses that are not reported in the manuscript. `13_key_results.R` gathers key tables in `output/KEY_RESULTS.txt`.

## License

MIT (see `LICENSE`).
