# =============================================================================
# 05_associations.R — Section D: associations with symptoms and memory, Figure 2
# =============================================================================
source("R/00_config.R"); source("R/functions.R")
start_log("05_associations")
datasets <- readRDS(file.path(DIR_DERIVED, "datasets.rds"))
tests <- readRDS(file.path(DIR_DERIVED, "tests.rds"))
logp("ADNI behavioural measure (config): ", ADNI_BEHAV_MEASURE, " | bootstrap resamples: ", N_BOOT_BETA)
COHORT_LABEL <- c(TRIAD_MK_main = "TRIAD", ADNI_main = "ADNI")
res <- list()
# Main analysis: CU + CI A+ only (ASSOC_GROUPS, decision 2026-12-09; applied here 2026-12-10 - previously whole sample by mistake)
for (nm in names(COHORT_LABEL)) {
  d <- datasets[[nm]]; d <- d[d$dx_group %in% ASSOC_GROUPS, ]
  logp(nm, ": association sample = ", paste(ASSOC_GROUPS, collapse = " + "), ", n = ", nrow(d))
  r <- run_D(nm, d, tests[[attr(datasets[[nm]], "meta")$cohort]])
  r$assoc$cohort <- COHORT_LABEL[nm]; res[[nm]] <- r$assoc
}
save_fig(plot_fig2(res), "Figure2_associations_forest", 9, 7.5,
         legend = paste("Standardised beta (95% CI) of regional tau SUVR on each measure, adjusted for age, sex and education.",
                        "Colour = BH-FDR p within cohort: dark red < 0.001; red < 0.01; light red < 0.05; grey = n.s."))
# Whole sample (all diagnostic groups, including CI A-): reference only, not reported
res_all <- list()
for (nm in names(COHORT_LABEL)) {
  r <- run_D(nm, datasets[[nm]], tests[[attr(datasets[[nm]], "meta")$cohort]], tag = "_wholesample")
  r$assoc$cohort <- COHORT_LABEL[nm]; res_all[[nm]] <- r$assoc
}
save_fig(plot_fig2(res, "subregions"), "FigureS_associations_forest_subregions", 9, 7.5)
end_log()
