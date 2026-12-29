# 26_memory_sensitivity.R — TRIAD memory composite: revised (RAVLT A6 + A7, A6 imputed) vs previous (RAVLT A7 only).
# Run AFTER a main run, as:  AMYG_MEM_VARIANT=A7 Rscript run_all.R 15 26
# Reads the main tables (output/tables) and the sensitivity tables (output/sensitivity_memA7/tables);
# writes output/sensitivity_memA7/tables/P_memory_composite_sensitivity.csv (aggregate estimates only).
source("R/00_config.R"); source("R/functions.R")
start_log("26_memory_sensitivity")
if (MEM_VARIANT != "A7") {
  logp("Not a sensitivity run (AMYG_MEM_VARIANT is not A7): nothing to compare.")
} else {
  MAIN <- file.path("output", "tables")
  SPEC <- list(
    N_stage_vs_reference              = list(k = c("set", "staging", "stage"), v = c("n", "mean_W", "ci_lo", "ci_hi")),
    N_stage_W_trend                   = list(k = "set", v = c("rho_std", "rho_alt", "alt_minus_std", "ci_lo", "ci_hi")),
    N_reclassified_vs_reference       = list(k = c("set", "group"), v = c("n", "mean_W", "ci_lo", "ci_hi")))   # O_* (longitudinal) dropped 2026-12-29
  rd <- function(dir, nm) { f <- file.path(dir, paste0(nm, ".csv")); if (!file.exists(f)) return(NULL)
    x <- as.data.frame(fread(f, colClasses = "character")); x[grepl("^TRIAD", x$set) & grepl("^Memory", x$measure), , drop = FALSE] }
  OUT <- list()
  for (nm in names(SPEC)) {
    a <- rd(MAIN, nm); b <- rd(DIR_TABLES, nm); s <- SPEC[[nm]]
    if (is.null(a) || is.null(b) || !nrow(a)) { logp(nm, ": missing in main or sensitivity output, skipped"); next }
    m <- merge(a[, c(s$k, s$v)], b[, c(s$k, s$v)], by = s$k, suffixes = c(".revised", ".A7only"), sort = FALSE)
    long <- do.call(rbind, lapply(s$v, function(v) data.frame(table = nm, key = do.call(paste, c(m[s$k], sep = " | ")), stat = v,
      revised = m[[paste0(v, ".revised")]], A7_only = m[[paste0(v, ".A7only")]])))
    num <- function(x) suppressWarnings(as.numeric(x))
    long$difference <- round(num(long$A7_only) - num(long$revised), 4)
    for (cc in c("revised", "A7_only")) { x <- num(long[[cc]]); long[[cc]] <- ifelse(is.na(x), long[[cc]], as.character(signif(x, 4))) }
    OUT[[nm]] <- long
    est <- long[long$stat %in% c("mean_W", "rho_std", "rho_alt", "slope_per_year", "beta_per_year", "difference"), ]
    logp(nm, ": ", nrow(m), " matched rows; largest |A7 only - revised| in the estimate = ", signif(max(abs(est$difference), na.rm = TRUE), 3))
  }
  if (length(OUT)) {
    res <- do.call(rbind, OUT); rownames(res) <- NULL
    logt(res[res$stat %in% c("mean_W", "alt_minus_std", "beta_per_year", "difference", "p_fdr") , ], "Revised vs A7-only composite (TRIAD), key statistics")
    save_tab(res, "P_memory_composite_sensitivity")
  }
}
end_log()
