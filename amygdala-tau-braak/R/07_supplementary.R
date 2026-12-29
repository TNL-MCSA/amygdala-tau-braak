# =============================================================================
# 07_supplementary.R — Section F: sensitivity and supplementary analyses
#   F1 alternative staging: already in 03/04 for the main sets (and below for each set)
#   F2 QC sensitivity (WARN excluded)       -> ADNI_qcsens, TRIAD_MK_qcsens
#   F3 TRIAD blurred images                 -> TRIAD_MK_blur
#   F4 TRIAD flortaucipir bridge (blurred)  -> TRIAD_AV_blur (unstable fits not used for staging)
#   F5 ADNI phase: ADNI-3 only + phase as covariate
#   F6 amyloid definition: main status vs centiloid >= 24
# Each sensitivity set refits its own Gaussian-mixture thresholds and staging.
# =============================================================================
source("R/00_config.R"); source("R/functions.R")
`%||%` <- function(a, b) if (is.null(a) || is.na(a)) b else a
start_log("07_supplementary")
datasets <- readRDS(file.path(DIR_DERIVED, "datasets.rds"))
tests <- readRDS(file.path(DIR_DERIVED, "tests.rds"))

SENS <- c(ADNI_qcsens = "F2 QC sensitivity", TRIAD_MK_qcsens = "F2 QC sensitivity",
          TRIAD_MK_blur = "F3 TRIAD MK-6240 blurred", TRIAD_AV_main = "TRIAD flortaucipir, MNI, unsmoothed (thresholds only)", TRIAD_AV_blur = "TRIAD flortaucipir, MNI (thresholds only)",
          ADNI_adni3 = "F5 ADNI-3 only", ADNI_MK = "ADNI MK-6240 (thresholds only: convergence with TRIAD)")
SENS <- SENS[names(SENS) %in% names(datasets)]
THRESHOLD_ONLY <- c("ADNI_MK", "TRIAD_AV_main", "TRIAD_AV_blur")

run_set <- function(nm) {
  hdr("================", SENS[nm], "—", nm, "================")
  d <- datasets[[nm]]
  logp("n = ", sup_n(nrow(d)))
  thr <- run_A(nm, d)
  # decision 2026-10-30: too few participants at Braak I-III for stage analyses ->
  # ADNI MK-6240 and TRIAD flortaucipir provide thresholds only (cross-cohort convergence, head-to-head, correlations)
  if (nm %in% THRESHOLD_ONLY) return(invisible(NULL))
  if (nm == "ADNI_MK" && !is.null(ADNI_MK_BORROW_FROM) && any(thr$unstable %in% TRUE | !is.finite(thr$threshold))) {
    src <- readRDS(derived_path("thresholds", ADNI_MK_BORROW_FROM)); bad <- thr$unstable %in% TRUE | !is.finite(thr$threshold)
    logp("  ADNI_MK: borrowing thresholds from ", ADNI_MK_BORROW_FROM, " for: ", paste(thr$roi[bad], collapse = ", "))
    for (r in thr$roi[bad]) { k <- which(thr$roi == r); s <- src[src$roi == r, ]
      thr[k, c("threshold", "ci_lo", "ci_hi")] <- s[, c("threshold", "ci_lo", "ci_hi")]
      thr$unstable[k] <- FALSE; thr$note[k] <- paste("borrowed from", ADNI_MK_BORROW_FROM) }
    save_tab(thr, "A_thresholds_ADNI_MK_with_borrowed")
  }
  d <- run_B(nm, d, thr, block_unstable = (nm %in% c("TRIAD_AV_blur", "ADNI_MK")))
  saveRDS(d, derived_path("staged", nm))
  ds <- run_C(nm, d, thr, "stage")
  run_C(nm, d, thr, "stage_alt")
  if (!is.null(ds)) save_fig(plot_fig1(list(fig1_data(ds, c(TRIAD_MK_blur = "TRIAD [\u00b9\u2078F]MK-6240, 6 mm FWHM", ADNI_adni3 = "ADNI-3 [\u00b9\u2078F]flortaucipir")[nm] %||% nm, "stage")), SENS[nm]), paste0("FigureS_regions_by_braak_stage_", nm), 9, 3.8)
  if (nm == "ADNI_MK") return(invisible(NULL))
  run_D(nm, d[d$dx_group %in% ASSOC_GROUPS, ], tests[[attr(d, "meta")$cohort]])
  # 2026-12-29: MBI discrimination (run_E / ROC) dropped from the paper

}
# Sets run in parallel (ADNI_MK last: it may borrow thresholds from another set).
# Each set's log is captured and printed in a fixed order, so the log reads as a serial run.
first <- setdiff(names(SENS), "ADNI_MK")
inner <- max(1, n_cores() %/% max(1, length(first)))
logs <- par_lapply(first, function(nm) { options(amyg.cores = inner)
  paste(capture.output(tryCatch(run_set(nm), error = function(e) cat("ERROR in", nm, ":", conditionMessage(e), "\n"))), collapse = "\n") })
for (k in seq_along(first)) cat(logs[[k]], "\n")
if (any(grepl("ERROR in", unlist(logs)))) stop("A sensitivity set failed - see the log above.")
if ("ADNI_MK" %in% names(SENS)) run_set("ADNI_MK")

# ---- F5b: ADNI with phase as a covariate -------------------------------------------
hdr("================ F5 ADNI: phase as covariate ================")
d <- readRDS(derived_path("staged", "ADNI_main")); thr <- readRDS(derived_path("thresholds", "ADNI_main"))
d$phase <- factor(d$phase)
logt(cat_table(d$phase, "phase"), "Phase levels (missing phase excluded from these models)")
run_C("ADNI_main", d, thr, "stage", extra_cov = "phase", tag = "_phasecov")
run_D("ADNI_main", d[d$dx_group %in% ASSOC_GROUPS, ], tests$ADNI, extra_cov = "phase", tag = "_phasecov")

# ---- F6: amyloid definition ----------------------------------------------------------
hdr("================ F6 Amyloid definition ================")
f6 <- list(); f6_auc <- list()
for (nm in c("TRIAD_MK_main", "ADNI_main")) {
  dz <- readRDS(derived_path("zscored", nm))   # z relative to the full-sample stage 0
  for (def in c("amy_status", "amy_status_cohort")) {
    lab <- if (def == "amy_status") paste0("centiloid >= ", CL_CUTOFF, " (main)") else "cohort-specific status"
    sub <- dz[dz[[def]] %in% 1, ]
    logp("\n", nm, " | amyloid-positive by ", lab, ": n = ", sup_n(nrow(sub)))
    cmp <- do.call(rbind, lapply(MAIN_REGIONS, function(r) rbind(compare_stages(sub, r, "1", "2"), compare_stages(sub, r, "2", "3"))))
    cmp$set <- nm; cmp$amyloid_definition <- lab; cmp$n_amyloid_pos <- sup_n(nrow(sub))
    f6[[paste(nm, def)]] <- cmp
  }
}
f6 <- do.call(rbind, f6); logt(f6[, c("set", "amyloid_definition", "region", "comparison", "n_lower", "n_higher", "adj_diff", "p_lm", "p_welch", "note")], "F6 stage comparisons in amyloid-positive participants")
save_tab(f6, "F6_stage_comparisons_amyloid_definitions")

# ---- Overview of key results across sets ------------------------------------------------
hdr("================ Key results across analysis sets ================")
rd <- function(f) { p <- file.path(DIR_TABLES, f); if (file.exists(p)) fread(p, data.table = FALSE) else NULL }
ALL <- c("TRIAD_MK_main", "ADNI_main", setdiff(names(SENS), "ADNI_MK"))
key <- do.call(rbind, lapply(ALL, function(nm) {
  thr <- rd(paste0("A_thresholds_", nm, ".csv"))
  cmp <- rd(paste0("C_stage_comparisons_", nm, ".csv")); cr <- rd(paste0("C_crossing_summary_", nm, ".csv"))
  g <- function(df, col, cond) if (is.null(df)) NA else { v <- df[[col]][cond(df)]; if (length(v)) v[1] else NA }
  data.frame(set = nm,
    amyg_threshold = g(thr, "threshold", function(x) x$roi == "amyg"),
    amyg_thr_unstable = g(thr, "unstable", function(x) x$roi == "amyg"),
    amyg_II_vs_I_adj_diff = g(cmp, "adj_diff", function(x) x$region == "Amygdala" & x$comparison == "Braak 2 vs 1"),
    amyg_II_vs_I_p = g(cmp, "p_lm", function(x) x$region == "Amygdala" & x$comparison == "Braak 2 vs 1"),
    amyg_crossing = g(cr, "crossing_stage", function(x) x$region == "Amygdala"),
    ca1_crossing = g(cr, "crossing_stage", function(x) x$region == "CA1"),
    prc_crossing = g(cr, "crossing_stage", function(x) x$region == "Perirhinal"))   # AUC columns dropped 2026-12-29
}))
logt(key); save_tab(key, "S_key_results_across_sets")

# ---- Are the amygdalar subregions worth separating? -------------------------------------
hdr("================ Subregions vs whole amygdala (main sets) ================")
sub_sets <- intersect(c("TRIAD_MK_main", "TRIAD_MK_blur", "ADNI_main"), c("TRIAD_MK_main", "ADNI_main", names(SENS)))
sub_sum <- do.call(rbind, lapply(sub_sets, function(nm) {
  cr <- rd(paste0("C_crossing_summary_", nm, ".csv")); cmp <- rd(paste0("C_stage_comparisons_", nm, ".csv"))
  bd <- rd(paste0("D_beta_differences_", nm, ".csv"))
  if (is.null(cr)) return(NULL)
  do.call(rbind, lapply(c("amyg", SUB_REGIONS), function(r) {
    L <- unname(REGION_LABELS[r])
    bdr <- if (!is.null(bd) && r != "amyg") bd[bd$region_1 == r & bd$region_2 == "amyg", ] else NULL
    data.frame(set = nm, region = L,
      crossing_stage = cr$crossing_stage[cr$region == L],
      II_vs_I_adj_diff_z = cmp$adj_diff[cmp$region == L & cmp$comparison == "Braak 2 vs 1"],
      III_vs_II_adj_diff_z = cmp$adj_diff[cmp$region == L & cmp$comparison == "Braak 3 vs 2"],
      n_tests_beta_diff_fdr_sig = if (is.null(bdr)) NA else sum(bdr$p_fdr < 0.05, na.rm = TRUE),
      n_tests_equivalent = if (is.null(bdr)) NA else sum(bdr$equivalent, na.rm = TRUE),
      n_tests = if (is.null(bdr)) NA else nrow(bdr),
      max_abs_beta_diff = if (is.null(bdr)) NA else max(abs(bdr$diff), na.rm = TRUE))
  }))
}))
logt(sub_sum); save_tab(sub_sum, "S_subregions_vs_whole_amygdala")
end_log()
