# =============================================================================
# 11_gmm_checks.R — robustness of the Gaussian-mixture thresholds
#   (1) Cross-cohort convergence for the same tracer:
#         MK-6240: TRIAD (blurred; unblurred as secondary) vs ADNI MK-6240
#         flortaucipir: TRIAD (blurred) vs ADNI
#       Difference in threshold with a bootstrap 95% CI (independent bootstrap draws).
#   (2) Sample-size stability: repeated subsamples of TRIAD MK-6240 at n = GMM_SUBSAMPLE_N,
#       (a) random, (b) amyloid composition matched to ADNI MK-6240 (fewer positives).
# =============================================================================
source("R/00_config.R"); source("R/functions.R")
start_log("11_gmm_checks")
datasets <- readRDS(file.path(DIR_DERIVED, "datasets.rds"))
have <- function(nm) file.exists(derived_path("thresholds", nm)) && file.exists(derived_path("threshold_boot", nm))

# ---- (1) cross-cohort convergence -----------------------------------------------------
PAIRS <- list(c("MK-6240", "TRIAD_MK_blur", "ADNI_MK"), c("MK-6240 (TRIAD unblurred)", "TRIAD_MK_main", "ADNI_MK"),
              c("flortaucipir", "TRIAD_AV_blur", "ADNI_main"))
conv <- list()
for (p in PAIRS) {
  if (!have(p[2]) || !have(p[3])) { logp("  ", p[1], ": thresholds missing for ", p[2], " or ", p[3], " - skipped"); next }
  t1 <- readRDS(derived_path("thresholds", p[2])); t2 <- readRDS(derived_path("thresholds", p[3]))
  b1 <- readRDS(derived_path("threshold_boot", p[2])); b2 <- readRDS(derived_path("threshold_boot", p[3]))
  for (r in GMM_ROIS) {
    a <- t1[t1$roi == r, ]; b <- t2[t2$roi == r, ]
    d <- b1[[r]] - b2[[r]][seq_along(b1[[r]])]
    ci <- if (sum(is.finite(d)) >= 10) quantile(d, c(.025, .975), na.rm = TRUE) else c(NA, NA)
    conv[[length(conv) + 1]] <- data.frame(tracer = p[1], set_triad = p[2], set_adni = p[3], roi = r,
      n_triad = a$n, n_adni = b$n,
      thr_triad = a$threshold, lo_triad = a$ci_lo, hi_triad = a$ci_hi, unstable_triad = a$unstable,
      thr_adni = b$threshold, lo_adni = b$ci_lo, hi_adni = b$ci_hi, unstable_adni = b$unstable,
      diff = a$threshold - b$threshold, diff_lo = ci[1], diff_hi = ci[2],
      ci_overlap = !(a$ci_lo > b$ci_hi | b$ci_lo > a$ci_hi),
      mu1_triad = a$mu1, mu1_adni = b$mu1, mu2_triad = a$mu2, mu2_adni = b$mu2,
      pro2_triad = a$pro2, pro2_adni = b$pro2)
  }
}
if (length(conv)) {
  conv <- do.call(rbind, conv); rownames(conv) <- NULL
  hdr("Cross-cohort convergence of thresholds (SUVR)")
  logt(conv[, c("tracer", "roi", "thr_triad", "thr_adni", "diff", "diff_lo", "diff_hi", "ci_overlap", "mu1_triad", "mu1_adni")])
  save_tab(conv, "J_gmm_cross_cohort_convergence")
  pd <- rbind(data.frame(tracer = conv$tracer, roi = conv$roi, cohort = "TRIAD", thr = conv$thr_triad, lo = conv$lo_triad, hi = conv$hi_triad),
              data.frame(tracer = conv$tracer, roi = conv$roi, cohort = "ADNI", thr = conv$thr_adni, lo = conv$lo_adni, hi = conv$hi_adni))
  pd$roi <- factor(pd$roi, rev(GMM_ROIS))
  p <- ggplot(pd, aes(thr, roi, colour = cohort)) +
    geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.5), size = 0.3) +
    facet_wrap(~tracer, scales = "free_x") +
    scale_colour_manual(values = c(TRIAD = "#2E86C1", ADNI = "#C0392B")) +
    labs(x = "Gaussian-mixture threshold (SUVR, bootstrap 95% CI)", y = NULL, colour = NULL) +
    theme_pub(10) + theme(legend.position = "top")
  save_fig(p, "FigureS_gmm_thresholds_across_cohorts", 11, 6)
}

# ---- (2) sample-size stability --------------------------------------------------------
hdr("Sample-size stability of the thresholds (subsamples of TRIAD MK-6240)")
target_pos <- { a <- datasets$ADNI_MK$cl24; if (is.null(a) || sum(!is.na(a)) < 10) NA else mean(a, na.rm = TRUE) }
logp("  ADNI MK-6240 share with centiloid >= ", CL_CUTOFF, ": ", round(100 * target_pos, 1), "% (composition target)")
one_fit <- function(x) {
  fit <- tryCatch(Mclust(x, G = 2, modelNames = "V", verbose = FALSE), error = function(e) NULL)
  if (is.null(fit)) return(NA_real_)
  p <- order_components(fit$parameters$mean, sqrt(fit$parameters$variance$sigmasq), fit$parameters$pro)
  gmm_root(p$mu, p$sd, p$pro)
}
stab <- list()
for (src in c("TRIAD_MK_blur", "TRIAD_MK_main")) {
  d <- datasets[[src]]; full <- readRDS(derived_path("thresholds", src))
  for (design in c("random", "ADNI-MK composition")) {
    if (design != "random" && !is.finite(target_pos)) next
    pool <- if (design == "random") seq_len(nrow(d)) else which(!is.na(d$cl24))
    w <- if (design == "random") NULL else ifelse(d$cl24[pool] == 1, target_pos / mean(d$cl24[pool] == 1),
                                                  (1 - target_pos) / mean(d$cl24[pool] == 0))
    for (n in GMM_SUBSAMPLE_N) {
      if (n >= length(pool)) next
      set.seed(SEED + n)
      idx <- replicate(GMM_SUBSAMPLE_REPS, sample(pool, n, replace = FALSE, prob = w), simplify = FALSE)
      rr <- c("amyg", "ca1", "prc", SUB_REGIONS, BRAAK_ROIS, ALT_ROIS)
      TH <- par_lapply(rr, function(r) vapply(idx, function(i) one_fit(d[[r]][i][is.finite(d[[r]][i])]), 0))
      for (q in seq_along(rr)) { r <- rr[q]
        th <- TH[[q]]
        f <- full[full$roi == r, ]
        ok <- is.finite(th)
        stab[[length(stab) + 1]] <- data.frame(source = src, design = design, n = n, roi = r, reps = length(th),
          pct_failed = 100 * mean(!ok), full_threshold = f$threshold,
          median_thr = if (any(ok)) median(th[ok]) else NA,
          p05 = if (any(ok)) quantile(th[ok], .05) else NA, p95 = if (any(ok)) quantile(th[ok], .95) else NA,
          rmse_vs_full = if (any(ok)) sqrt(mean((th[ok] - f$threshold)^2)) else NA,
          pct_within_full_ci = if (any(ok)) 100 * mean(th[ok] >= f$ci_lo & th[ok] <= f$ci_hi) else NA)
      }
    }
  }
}
stab <- do.call(rbind, stab); rownames(stab) <- NULL
logt(stab[stab$roi %in% c("amyg", "ca1", "prc", "braak2", "braak6"), c("source", "design", "n", "roi", "pct_failed", "median_thr", "p05", "p95", "rmse_vs_full")])
save_tab(stab, "J_gmm_sample_size_stability")
sm <- aggregate(cbind(pct_failed, rmse_vs_full) ~ source + design + n, data = stab, FUN = function(v) round(mean(v), 3))
logt(sm, "Averaged over ROIs"); save_tab(sm, "J_gmm_sample_size_stability_summary")
p <- ggplot(stab[stab$roi %in% c("amyg", "ca1", "prc", BRAAK_ROIS), ], aes(factor(n), rmse_vs_full, colour = design, group = design)) +
  geom_line() + geom_point() + facet_wrap(~ source + roi, scales = "free_x", nrow = 2) +
  labs(x = "Subsample size", y = "RMSE of threshold vs full-sample threshold (SUVR)", colour = NULL) +
  theme_pub(9) + theme(legend.position = "top", axis.text.x = element_text(angle = 45, hjust = 1))
save_fig(p, "FigureS_gmm_sample_size_stability", 13, 5.5)
end_log()
