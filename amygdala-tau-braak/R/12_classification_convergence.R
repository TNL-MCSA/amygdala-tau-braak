# =============================================================================
# 12_classification_convergence.R — do regions classify the same participants as positive?
#   Each region positive = SUVR > its own Gaussian-mixture threshold.
#   Pairs: each amygdalar subregion vs whole amygdala (and subregions vs each other);
#          amygdala vs CA1 and amygdala vs perirhinal (title claim at the individual level).
#   Samples: whole sample; Braak 0-II; Braak I-II (where an earlier marker would show).
#   Agreement %, Cohen's kappa (bootstrap 95% CI), discordance direction (exact McNemar test).
# =============================================================================
source("R/00_config.R"); source("R/functions.R")
start_log("12_classification_convergence")
PAIRS <- rbind(c("bl", "amyg"), c("lat", "amyg"), c("nuc", "amyg"), c("bl", "lat"), c("bl", "nuc"), c("lat", "nuc"),
               c("amyg", "ca1"), c("amyg", "prc"))
SAMPLES <- list(`whole sample` = as.character(0:6), `Braak 0-II` = c("0", "1", "2"), `Braak I-II` = c("1", "2"))
kappa2 <- function(a, b) { po <- mean(a == b); pe <- mean(a) * mean(b) + mean(!a) * mean(!b); if (pe == 1) NA else (po - pe) / (1 - pe) }
out <- list()
for (nm in c("TRIAD_MK_main", "ADNI_main", "TRIAD_MK_blur")) {
  if (!file.exists(derived_path("staged", nm))) next
  d <- readRDS(derived_path("staged", nm)); thr <- readRDS(derived_path("thresholds", nm))
  pos <- function(r) d[[r]] > thr$threshold[thr$roi == r]
  grid <- expand.grid(p = seq_len(nrow(PAIRS)), s = names(SAMPLES), stringsAsFactors = FALSE)
  res <- do.call(rbind, par_lapply(seq_len(nrow(grid)), function(g) {
    r1 <- PAIRS[grid$p[g], 1]; r2 <- PAIRS[grid$p[g], 2]; smp <- grid$s[g]
    k <- d$stage %in% SAMPLES[[smp]]
    a <- pos(r1)[k]; b <- pos(r2)[k]; ok <- !is.na(a) & !is.na(b); a <- a[ok]; b <- b[ok]; n <- length(a)
    n10 <- sum(a & !b); n01 <- sum(!a & b)
    set.seed(SEED)
    kb <- if (n >= MIN_N_MODEL) replicate(N_BOOT_BETA, { i <- sample.int(n, replace = TRUE); kappa2(a[i], b[i]) }) else NA
    data.frame(set = nm, sample = smp, region_1 = unname(REGION_LABELS[r1]), region_2 = unname(REGION_LABELS[r2]), n = n,
               both_pos = sum(a & b), only_1 = n10, only_2 = n01, both_neg = sum(!a & !b),
               pct_pos_1 = if (n) 100 * mean(a) else NA, pct_pos_2 = if (n) 100 * mean(b) else NA,
               agreement_pct = if (n) 100 * mean(a == b) else NA,
               kappa = if (n) kappa2(a, b) else NA,
               kappa_lo = if (n >= MIN_N_MODEL) quantile(kb, .025, na.rm = TRUE) else NA,
               kappa_hi = if (n >= MIN_N_MODEL) quantile(kb, .975, na.rm = TRUE) else NA,
               mcnemar_p = if (n10 + n01 > 0) binom.test(n10, n10 + n01)$p.value else NA)
  }))
  res$mcnemar_p_fdr <- p.adjust(res$mcnemar_p, "BH")
  cnt <- c("n", "both_pos", "only_1", "only_2", "both_neg"); res[cnt] <- lapply(res[cnt], sup_n)
  hdr(nm)
  logt(res[, c("sample", "region_1", "region_2", "n", "only_1", "only_2", "pct_pos_1", "pct_pos_2", "agreement_pct", "kappa", "kappa_lo", "kappa_hi", "mcnemar_p_fdr")])
  out[[nm]] <- res
}
all <- do.call(rbind, out); rownames(all) <- NULL
save_tab(all, "L_classification_convergence")
logp("\nonly_1 = positive by region 1 only; only_2 = positive by region 2 only. McNemar p (FDR within set) tests whether discordance is one-sided.")
end_log()
