# =============================================================================
# 28_roi_correlations.R — collinearity of the three main regions (amygdala, CA1, perirhinal)
#   Association sample (CU + CI A+), both cohorts, complete cases on the three regions + covariates.
#   (1) Pearson r with 95% CI for each pair of regions
#   (2) Partial r, adjusted for age, sex and education
#   (3) Variance inflation factor of each region in the three-region model (with covariates)
#   Aggregate output only.
# =============================================================================
source("R/00_config.R"); source("R/functions.R")
start_log("28_roi_correlations")
datasets <- readRDS(file.path(DIR_DERIVED, "datasets.rds"))
COHORT_LABEL <- c(TRIAD_MK_main = "TRIAD", ADNI_main = "ADNI")
RG <- MAIN_REGIONS
PAIRS <- list(c("amyg", "ca1"), c("amyg", "prc"), c("ca1", "prc"))

out_r <- list(); out_v <- list()
for (nm in names(COHORT_LABEL)) {
  d <- as.data.frame(datasets[[nm]]); d <- d[d$dx_group %in% ASSOC_GROUPS, ]
  d <- d[complete.cases(d[, c(RG, "age", "sex", "educ")]), ]
  logp(nm, ": n = ", nrow(d))
  if (nrow(d) < MIN_N_MODEL) { logp("  skipped: n < MIN_N_MODEL"); next }
  cov_res <- function(v) resid(lm(as.formula(paste(v, "~ age + sex + educ")), data = d))
  for (p in PAIRS) {
    ct <- cor.test(d[[p[1]]], d[[p[2]]])
    pc <- cor.test(cov_res(p[1]), cov_res(p[2]))
    out_r[[length(out_r) + 1]] <- data.frame(cohort = COHORT_LABEL[[nm]], pair = paste(p, collapse = "-"), n = nrow(d),
      r = unname(ct$estimate), r_lo = ct$conf.int[1], r_hi = ct$conf.int[2],
      partial_r = unname(pc$estimate), partial_lo = pc$conf.int[1], partial_hi = pc$conf.int[2])
  }
  for (v in RG) {
    others <- setdiff(RG, v)
    r2 <- summary(lm(as.formula(paste(v, "~", paste(c(others, "age", "sex", "educ"), collapse = " + "))), data = d))$r.squared
    out_v[[length(out_v) + 1]] <- data.frame(cohort = COHORT_LABEL[[nm]], region = v, n = nrow(d), r2_on_others = r2, vif = 1 / (1 - r2))
  }
}
tab_r <- do.call(rbind, out_r); tab_v <- do.call(rbind, out_v)
num <- function(df) { i <- sapply(df, is.numeric) & !names(df) %in% "n"; df[i] <- lapply(df[i], round, 3); df }
save_tab(num(tab_r), "R_roi_correlations")
save_tab(num(tab_v), "R_roi_vif")
hdr("Pearson and partial (age, sex, education) correlations between regions")
print(num(tab_r), row.names = FALSE)
hdr("Variance inflation factor in the three-region model")
print(num(tab_v), row.names = FALSE)
end_log()
