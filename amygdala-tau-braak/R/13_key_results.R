# =============================================================================
# 13_key_results.R — one short text file with the key tables (output/KEY_RESULTS.txt)
#   Everything here is read from saved aggregate CSVs.
# =============================================================================
source("R/00_config.R"); source("R/functions.R")
out <- file.path(DIR_OUT, "KEY_RESULTS.txt")
con <- file(out, "wt"); sink(con)
rd <- function(f) { p <- file.path(DIR_TABLES, paste0(f, ".csv")); if (file.exists(p)) fread(p, data.table = FALSE) else NULL }
show <- function(title, f, rows = NULL, cols = NULL) {
  x <- rd(f); cat("\n=====", title, "=====  [", f, ".csv]\n", sep = "")
  if (is.null(x)) { cat("(not available)\n"); return(invisible()) }
  if (!is.null(rows)) x <- x[rows(x), , drop = FALSE]
  if (!is.null(cols)) x <- x[, intersect(cols, names(x)), drop = FALSE]
  print(x, row.names = FALSE, digits = 3)
}
cat("KEY RESULTS |", format(Sys.time(), "%Y-%m-%d %H:%M"), "| DATA_MODE =", DATA_MODE,
    "| TRIAD_MAIN_SITES =", paste(TRIAD_MAIN_SITES %||% "all", collapse = ","), "| ADNI_MK_BORROW_FROM =", ADNI_MK_BORROW_FROM %||% "none", "\n")
cat("Failed checks (all logs):\n")
fails <- unlist(lapply(list.files(DIR_LOGS, "\\.log$", full.names = TRUE), function(f) grep("CHECK FAIL", readLines(f), value = TRUE)))
cat(if (length(fails)) paste(fails, collapse = "\n") else "none", "\n")
show("Flow (final n per set)", "01_flow_tables", rows = function(x) !duplicated(x$set, fromLast = TRUE))
show("Thresholds, main sets", "A_thresholds_main_SUVR", cols = c("set", "roi", "n", "threshold", "ci_lo", "ci_hi", "unstable"))
for (nm in c("TRIAD_MK_main", "ADNI_main")) {
  show(paste("Stage distribution", nm), paste0("B_stage_distribution_", nm))
  show(paste("Reclassification", nm), paste0("B_reclassification_", nm))
  show(paste("Crossing stage", nm), paste0("C_crossing_summary_", nm))
  show(paste("Crossing stage, alternative staging", nm), paste0("C_crossing_summary_", nm, "_altstaging"))
  show(paste("Positivity by stage (amygdala, CA1, perirhinal)", nm), paste0("C_positivity_by_stage_", nm),
       rows = function(x) x$region %in% c("Amygdala", "CA1", "Perirhinal"), cols = c("region", "stage", "n", "prop_pos", "prop_pos_lo", "prop_pos_hi", "median_z", "thr_z"))
  show(paste("Stage comparisons", nm), paste0("C_stage_comparisons_", nm), cols = c("region", "comparison", "n_lower", "n_higher", "adj_diff", "p_lm", "p_welch"))
  show(paste("Associations (CU + CI A+), main family", nm), paste0("D_associations_", nm), rows = function(x) x$family == "main",
       cols = c("test_label", "region_label", "n", "beta_std", "ci_lo", "ci_hi", "p_fdr"))
  show(paste("Beta differences between regions", nm), paste0("D_beta_differences_", nm),
       cols = c("test_label", "comparison", "diff", "ci_lo", "ci_hi", "p_fdr", "equivalent"))
  show(paste("Associations, whole sample (reference, not reported), main family", nm), paste0("D_associations_", nm, "_wholesample"), rows = function(x) x$family == "main",
       cols = c("test_label", "region_label", "n", "beta_std", "ci_lo", "ci_hi", "p_fdr"))
}
show("Amygdala: standard vs alternative staging", "C_amygdala_standard_vs_alternative_staging")
show("Key results across sets", "S_key_results_across_sets")
show("Subregions vs whole amygdala", "S_subregions_vs_whole_amygdala")
show("Correlation with Braak II vs III (Spearman, amygdala/CA1/perirhinal)", "H_braak2_vs_braak3_correlation_all_sets",
     rows = function(x) x$method == "spearman" & x$region %in% c("Amygdala", "CA1", "Perirhinal"),
     cols = c("set", "region", "n", "r_braak2", "comparator", "r_comparator", "diff", "diff_ci_lo", "diff_ci_hi", "mrr_p"))
show("Threshold methods: SNR and thresholds", "M_threshold_methods_thresholds",
     rows = function(x) x$roi %in% c("amyg", "ca1", "prc", "braak1", "braak2", "braak3"),
     cols = c("set", "roi", "method", "threshold", "z_ref", "ref_cv_pct", "component_separation_d", "share_positive_component"))
show("Threshold methods: staging and early regions", "M_threshold_methods_summary",
     cols = c("set", "method", "pct_stage0", "pct_stage_IV_VI", "pct_discordant", "pct_discordant_alt", "n_stage_I", "n_stage_II", "n_stage_III",
              "crossing_amyg", "crossing_ca1", "crossing_prc", "pos_II_amyg", "pos_II_ca1", "pos_II_prc",
              "BraakI_II_amyg_only", "BraakI_II_ca1_only", "BraakI_II_mcnemar_p"))
show("Mean W-score vs Braak 0 A- by stage (stages I-IV)", "N_stage_vs_reference", rows = function(x) x$stage %in% 1:4)
show("Same stage, alternative minus standard (W units)", "N_stage_vs_reference_alt_minus_std", rows = function(x) x$stage %in% 1:4)
show("Stage-W trend (Spearman), alternative minus standard", "N_stage_W_trend")
show("Participants changing stage: profiles", "N_reclassified_profiles")
show("Stage changers and stable groups: W-score vs Braak 0 A-", "N_reclassified_vs_reference")
show("Amyloid by group (reference, stable, changers)", "N_amyloid_by_group")
show("Regional positivity within Braak I-II (amygdala, CA1, perirhinal; +/- Braak II SUVR)", "N_amygdala_positivity_within_BraakI_II")
show("EBM with lingual: effect on the main sequence and lingual position", "P_ebm_lingual_vs_main")
for (nm in c("TRIAD_MK_main", "ADNI_main")) show(paste0("EBM with lingual, key pairs: ", nm), paste0("P_ebm_lingual_key_pairs_", nm),
                                                 rows = function(x) grepl("Lingual", x$comparison))
for (fam in names(INC_FAMILIES)) for (nm in c("TRIAD_MK_main", "ADNI_main")) show(paste0("Shared vs unique variance (", fam, "), ", nm), paste0("R_incremental_fit_", fam, "_", nm),
  cols = c("test_label", "region_label", "n", "tau_total", "shared", "unique_r2", "pct_of_tau", "beta_single", "beta_adjusted", "beta_adj_lo", "beta_adj_hi", "p_fdr"))
show("Correlations between amygdala, CA1 and perirhinal (CU + CI A+)", "R_roi_correlations")
show("Variance inflation factors, three-region model", "R_roi_vif")
show("PRECISION: alternative minus standard (Braak II + amygdala vs Braak II; staging)", "Q_precision_summary")
show("Precision: within-person variance components (CU A-), TRIAD", "Q_within_person_precision_TRIAD_MK_main")
show("Precision: within-person variance components (CU A-), ADNI", "Q_within_person_precision_ADNI_main")
show("Precision: thresholds", "Q_threshold_precision")
show("Precision: stage stability under threshold uncertainty", "Q_stage_stability_threshold_bootstrap")
for (nm in c("TRIAD_MK_main", "ADNI_main", "TRIAD_MK_blur")) {
  show(paste0("EBM sequence: ", nm), paste0("P_ebm_sequence_", nm))
  show(paste0("EBM key pairwise orderings: ", nm), paste0("P_ebm_key_pairs_", nm))
  show(paste0("EBM mixtures: ", nm), paste0("P_ebm_mixtures_", nm), cols = c("event", "mu_normal", "mu_abnormal", "prop_abnormal", "separation"))
  show(paste0("EBM stage by Braak stage: ", nm), paste0("P_ebm_stage_by_braak_", nm))
  show(paste0("EBM stage by group: ", nm), paste0("P_ebm_stage_by_group_", nm))
}
show("ROI checks: amygdala definitions", "R_roi_check_amygdala")
show("Clinical profile by stage (memory, MBI, CDR-SB)", "N_clinical_by_stage",
     rows = function(x) grepl("Memory|MBI|CDR", x$measure) & x$stage %in% 0:6, cols = c("set", "staging", "measure", "stage", "n", "mean", "lo", "hi"))
show("Classification convergence", "L_classification_convergence",
     cols = c("set", "sample", "region_1", "region_2", "n", "only_1", "only_2", "agreement_pct", "kappa", "kappa_lo", "kappa_hi", "mcnemar_p_fdr"))
show("Threshold convergence across cohorts", "J_gmm_cross_cohort_convergence",
     cols = c("tracer", "roi", "thr_triad", "thr_adni", "diff", "diff_lo", "diff_hi", "ci_overlap"))
show("Threshold stability by sample size (mean over ROIs)", "J_gmm_sample_size_stability_summary")
show("TRIAD MK-6240 baselines by site (all sites)", "01_TRIAD_site_composition")
show("F6 amyloid definitions: stage comparisons", "F6_stage_comparisons_amyloid_definitions",
     cols = c("set", "amyloid_definition", "region", "comparison", "n_lower", "n_higher", "adj_diff", "p_lm"))
show("Table 1 TRIAD", "G_table1_TRIAD_MK_main"); show("Table 1 ADNI", "G_table1_ADNI_main")
sink(); close(con)
cat("Wrote", out, "\n")
# gather figure legends written by save_fig()
lf <- list.files(file.path(DIR_FIGS, "legends"), pattern = "\\.txt$", full.names = TRUE)
if (length(lf)) { writeLines(unlist(lapply(sort(lf), readLines)), file.path(DIR_OUT, "FIGURE_LEGENDS.txt")); cat("Wrote", file.path(DIR_OUT, "FIGURE_LEGENDS.txt"), "\n") }
