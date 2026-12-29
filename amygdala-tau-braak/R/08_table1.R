# =============================================================================
# 08_table1.R — Section G: descriptive table (Table 1), per cohort, overall and by class
# =============================================================================
source("R/00_config.R"); source("R/functions.R")
start_log("08_table1")
logp("Groups: CU; CI A+ / CI A- = impaired with centiloid >= / < ", CL_CUTOFF)
tests <- readRDS(file.path(DIR_DERIVED, "tests.rds"))

mean_sd <- function(x) { x <- x[is.finite(x)]; if (length(x) < SMALL_CELL) return("<5 values")
  sprintf("%.1f (%.1f)", mean(x), sd(x)) }
med_iqr <- function(x, dg = 1) { x <- x[is.finite(x)]; if (length(x) < SMALL_CELL) return("<5 values")
  q <- quantile(x, c(.25, .5, .75)); sprintf(paste0("%.", dg, "f [%.", dg, "f, %.", dg, "f]"), q[2], q[1], q[3]) }
cnt <- function(cond, n) { k <- sum(cond, na.rm = TRUE); if (n == 0) return("-"); n_pct(k, n) }
nmiss <- function(x) sup_n(sum(is.na(x)))

table1 <- function(d, cohort) {
  groups <- c(list(All = rep(TRUE, nrow(d))),
              lapply(setNames(nm = c("CU", "CI A+", "CI A-")), function(g) d$dx_group %in% g))
  tt <- tests[[cohort]]
  rows <- list()
  add <- function(var, f) rows[[length(rows) + 1]] <<- c(variable = var, sapply(groups, function(g) f(d[g, , drop = FALSE])))
  add("n", function(x) sup_n(nrow(x)))
  add("Age, years, mean (SD)", function(x) mean_sd(x$age))
  add("Female, n (%)", function(x) cnt(x$sex == "Female", nrow(x)))
  add("Education, years, mean (SD)", function(x) mean_sd(x$educ))
  add("Not in CU / CI A+ / CI A- (impaired without centiloid, unclassified, no diagnosis), n",
      function(x) sup_n(sum(!(x$dx_group %in% c("CU", "CI A+", "CI A-")))))
  if (cohort == "TRIAD") {
    add("Clinical diagnosis AD spectrum, n (%)", function(x) cnt(x$clin == "AD", nrow(x)))
    add("Clinical diagnosis non-AD, n (%)", function(x) cnt(x$clin == "NAD", nrow(x)))
    add("SCI/SCC, n (%)", function(x) cnt(x$dx_detail %in% TRIAD_SCI_LABELS & x$dx_group == "CU", nrow(x)))
  } else {
    add("MCI, n (%)", function(x) cnt(x$dx_detail == "MCI", nrow(x)))
    add("Dementia, n (%)", function(x) cnt(x$dx_detail == "Dementia", nrow(x)))
  }
  add(paste0("Amyloid positive (centiloid >= ", CL_CUTOFF, "), n (%) of available"), function(x) cnt(x$amy_status == 1, sum(!is.na(x$amy_status))))
  add(if (cohort == "ADNI") "No centiloid value (no amyloid scan within 1 year or QC fail), n" else "No centiloid value, n", function(x) nmiss(x$amy_status))
  add(if (cohort == "ADNI") "Amyloid positive (ADNI amy_AMYLOID_STATUS), n (%) of available" else "Amyloid positive (TRIAD CL_amyloid_status, 20 CL), n (%) of available",
      function(x) cnt(x$amy_status_cohort == 1, sum(!is.na(x$amy_status_cohort))))
  add("Centiloid, median [IQR]", function(x) med_iqr(x$cl))
  add("APOE e4 carrier, n (%) of available", function(x) cnt(x$apoe4 == 1, sum(!is.na(x$apoe4))))
  add("APOE missing, n", function(x) nmiss(x$apoe4))
  add("MMSE, median [IQR]", function(x) med_iqr(x$mmse, 0))
  add("MoCA, median [IQR]", function(x) med_iqr(x$moca, 0))
  add("CDR-SB, median [IQR]", function(x) med_iqr(x$cdrsb))
  add("CDR global 0, n (%) of available", function(x) cnt(x$cdr_global == 0, sum(!is.na(x$cdr_global))))
  add("CDR global 0.5, n (%) of available", function(x) cnt(x$cdr_global == 0.5, sum(!is.na(x$cdr_global))))
  add("CDR global >= 1, n (%) of available", function(x) cnt(x$cdr_global >= 1, sum(!is.na(x$cdr_global))))
  if (cohort == "ADNI") for (ph in c("ADNI2", "ADNI3", "ADNI4")) add(paste0("Phase ", ph, ", n (%)"), function(x) cnt(x$phase == ph, nrow(x)))
  for (st in STAGE_LEVELS) add(paste0("Braak stage ", st, ", n (%)"), function(x) cnt(x$stage == st, nrow(x)))
  # grouped stages for the publication Table 1 (27_publication_tables.R)
  for (gs in list(c("0", "0"), c("I-II", "1|2"), c("III-IV", "3|4"), c("V-VI", "5|6")))
    add(paste0("Braak group ", gs[1], ", n (%)"), function(x) cnt(x$stage %in% strsplit(gs[2], "\\|")[[1]], nrow(x)))
  add("Braak group discordant, n (%)", function(x) cnt(x$stage %in% c("DH", "DHS", "D"), nrow(x)))
  add("Braak stage not assigned, n", function(x) nmiss(x$stage))
  # 2026-12-29: MBI row dropped (MBI classification removed from the paper)
  for (i in seq_len(nrow(tt))) {
    gcol <- paste0("gap_", tt$instrument[i])
    add(paste0(tt$label[i], ": available, n (%)"), function(x) cnt(!is.na(x[[tt$col[i]]]), nrow(x)))
    add(paste0(tt$label[i], ": scan-assessment gap, days, median [IQR]"), function(x)
      if (gcol %in% names(x)) med_iqr(x[[gcol]][!is.na(x[[tt$col[i]]])], 0) else "-")
  }
  out <- as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE)
  names(out) <- c("variable", names(groups))
  out
}

for (nm in c("TRIAD_MK_main", "ADNI_main")) {
  d <- readRDS(derived_path("staged", nm))
  t1 <- table1(d, attr(d, "meta")$cohort)
  logt(t1[1:12, ], paste("Table 1 (first rows) —", nm)); save_tab(t1, paste0("G_table1_", nm))
}
end_log()
