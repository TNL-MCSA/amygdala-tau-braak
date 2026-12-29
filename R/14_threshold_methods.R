# =============================================================================
# 14_threshold_methods.R — how should positivity thresholds be defined?
#   Methods (per ROI, per set):
#     M1 GMM, equal WEIGHTED densities (current; depends on the share of positives)
#     M2 GMM, equal UNWEIGHTED densities (equal priors; removes the prevalence effect)
#     M3 GMM negative component mean + 2.5 SD (fixed specificity vs the fitted tau-negative distribution)
#     M4 GMM negative component mean + 2.0 SD
#     M5 CU A- reference group mean + 2.5 SD (like the former young-adult approach, with older CU A-)
#   For each method: discordant staging rate, stage distribution, crossing stage and % positive at Braak II
#   (amygdala, CA1, perirhinal), amygdala-vs-CA1 discordance at Braak I-II, MK-6240 vs FTP agreement.
#   SNR diagnostics per ROI: CV in the CU A- reference, separation of the mixture components.
# =============================================================================
source("R/00_config.R"); source("R/functions.R")
start_log("14_threshold_methods")
datasets <- readRDS(file.path(DIR_DERIVED, "datasets.rds"))
METHODS <- c(M1 = "GMM equal weighted density (current)", M2 = "GMM equal unweighted density",
             M3 = "GMM negative component + 2.5 SD", M4 = "GMM negative component + 2.0 SD",
             M5 = "CU A- reference + 2.5 SD")
ALT <- c("braak1", "braak2_amyg", "braak3_noamyg", "braak4", "braak5", "braak6")

thresholds_all <- function(d) {
  ref <- d$dx_group %in% "CU" & d$cl24 %in% 0
  do.call(rbind, lapply(GMM_ROIS, function(r) {
    x <- d[[r]][is.finite(d[[r]])]
    fit <- tryCatch(Mclust(x, G = 2, modelNames = "V", verbose = FALSE), error = function(e) NULL)
    p <- if (is.null(fit)) NULL else order_components(fit$parameters$mean, sqrt(fit$parameters$variance$sigmasq), fit$parameters$pro)
    xr <- d[[r]][ref & is.finite(d[[r]])]
    mr <- if (length(xr) >= SMALL_CELL) mean(xr) else NA; sr <- if (length(xr) >= SMALL_CELL) sd(xr) else NA
    p <- if (is.null(p)) NULL else lapply(p, unname)
    th <- c(M1 = if (is.null(p)) NA else gmm_root(p$mu, p$sd, p$pro),
            M2 = if (is.null(p)) NA else gmm_root(p$mu, p$sd, c(.5, .5)),
            M3 = if (is.null(p)) NA else unname(p$mu[1] + 2.5 * p$sd[1]),
            M4 = if (is.null(p)) NA else unname(p$mu[1] + 2.0 * p$sd[1]),
            M5 = mr + 2.5 * sr)
    data.frame(roi = r, method = names(th), threshold = unname(th), z_ref = unname((th - mr) / sr),
               n_ref = sup_n(length(xr)), ref_cv_pct = 100 * sr / mr,
               component_separation_d = if (is.null(p)) NA else (p$mu[2] - p$mu[1]) / p$sd[1],
               share_positive_component = if (is.null(p)) NA else p$pro[2])
  }))
}
pos_tab <- function(d, thr, stage, r) {
  t <- thr$threshold[thr$roi == r]
  sapply(as.character(0:6), function(s) { v <- d[[r]][stage %in% s & is.finite(d[[r]])]; c(n = length(v), p = if (length(v)) mean(v > t) else NA) })
}
crossing <- function(pt) { ok <- pt["n", ] >= SMALL_CELL & pt["p", ] > 0.5; s <- colnames(pt)[ok][1]; if (is.na(s)) "none" else s }

TH <- list(); SUMM <- list(); STG <- list()
for (nm in c("TRIAD_MK_main", "ADNI_main", "TRIAD_MK_blur", "TRIAD_AV_main", "TRIAD_AV_blur", "ADNI_MK")) {
  d <- datasets[[nm]]; if (is.null(d)) next
  th <- thresholds_all(d); th$set <- nm; TH[[nm]] <- th
  for (m in names(METHODS)) {
    tm <- th[th$method == m, c("roi", "threshold")]
    if (any(!is.finite(tm$threshold[tm$roi %in% c(BRAAK_ROIS, ALT)]))) next
    st <- stage_with(d, tm, BRAAK_ROIS); sa <- stage_with(d, tm, ALT)
    STG[[paste(nm, m)]] <- list(thr = tm)
    k12 <- st %in% c("1", "2")
    pa <- d$amyg > tm$threshold[tm$roi == "amyg"]; pc <- d$ca1 > tm$threshold[tm$roi == "ca1"]
    a1 <- sum(pa[k12] & !pc[k12], na.rm = TRUE); c1 <- sum(!pa[k12] & pc[k12], na.rm = TRUE)
    pts <- lapply(c(amyg = "amyg", ca1 = "ca1", prc = "prc"), function(r) pos_tab(d, tm, st, r))
    SUMM[[paste(nm, m)]] <- data.frame(set = nm, method = m, method_label = METHODS[m], n = nrow(d),
      pct_stage0 = 100 * mean(st %in% "0"), pct_stage_IV_VI = 100 * mean(st %in% c("4", "5", "6")), pct_discordant = 100 * mean(st %in% c("DH", "DHS", "D")),
      pct_discordant_alt = 100 * mean(sa %in% c("DH", "DHS", "D")),
      n_stage_I = sup_n(sum(st %in% "1")), n_stage_II = sup_n(sum(st %in% "2")), n_stage_III = sup_n(sum(st %in% "3")),
      crossing_amyg = crossing(pts$amyg), crossing_ca1 = crossing(pts$ca1), crossing_prc = crossing(pts$prc),
      pos_II_amyg = if (pts$amyg["n", "2"] >= SMALL_CELL) round(100 * pts$amyg["p", "2"], 1) else NA,
      pos_II_ca1 = if (pts$ca1["n", "2"] >= SMALL_CELL) round(100 * pts$ca1["p", "2"], 1) else NA,
      pos_II_prc = if (pts$prc["n", "2"] >= SMALL_CELL) round(100 * pts$prc["p", "2"], 1) else NA,
      BraakI_II_amyg_only = sup_n(a1), BraakI_II_ca1_only = sup_n(c1),
      BraakI_II_mcnemar_p = if (a1 + c1 > 0) binom.test(a1, a1 + c1)$p.value else NA)
  }
}
th <- do.call(rbind, TH); rownames(th) <- NULL
summ <- do.call(rbind, SUMM); rownames(summ) <- NULL
hdr("SNR diagnostics (method-independent)")
snr <- th[th$method == "M1" & th$roi %in% c("amyg", SUB_REGIONS, "ca1", "prc", "braak1", "braak2", "braak3"),
          c("set", "roi", "n_ref", "ref_cv_pct", "component_separation_d", "share_positive_component")]
logt(snr, "CV in CU A- reference (%), mixture separation (mu2 - mu1) / sd1, share in the positive component")
hdr("Thresholds as z relative to the CU A- reference (common yardstick)")
zw <- reshape(th[th$roi %in% c("amyg", "ca1", "prc", "braak1", "braak2", "braak3"), c("set", "roi", "method", "z_ref")],
              idvar = c("set", "roi"), timevar = "method", direction = "wide")
logt(zw)
hdr("Staging and early-region results by method")
logt(summ[, c("set", "method", "pct_stage0", "pct_stage_IV_VI", "pct_discordant", "pct_discordant_alt", "n_stage_I", "n_stage_II", "n_stage_III",
              "crossing_amyg", "crossing_ca1", "crossing_prc", "pos_II_amyg", "pos_II_ca1", "pos_II_prc",
              "BraakI_II_amyg_only", "BraakI_II_ca1_only", "BraakI_II_mcnemar_p")])
save_tab(th, "M_threshold_methods_thresholds"); save_tab(summ, "M_threshold_methods_summary")

# ---- MK-6240 vs FTP agreement by method (same method for both tracers) ----------------------
H2H <- list()
for (v in list(list(tag = "main", mk = "mk", mk_set = "TRIAD_MK_main", av = "av", av_set = "TRIAD_AV_main"),
               list(tag = "MNI_CONC", mk = "mk_blur", mk_set = "TRIAD_MK_blur", av = "av_blur", av_set = "TRIAD_AV_blur"))) {
  f <- file.path(DIR_DERIVED, paste0("h2h_pairs_", v$tag, ".rds")); if (!file.exists(f)) next
  h <- readRDS(f)
  for (m in names(METHODS)) {
    k1 <- STG[[paste(v$mk_set, m)]]; k2 <- STG[[paste(v$av_set, m)]]
    if (is.null(k1) || is.null(k2)) next
    a <- agreement_stats(stage_with(h[[v$mk]], k1$thr, BRAAK_ROIS), stage_with(h[[v$av]], k2$thr, BRAAK_ROIS))
    H2H[[length(H2H) + 1]] <- data.frame(pairs = v$tag, mk_images = v$mk, method = m, t(a))
  }
}
if (length(H2H)) {
  h2 <- do.call(rbind, H2H); h2$n <- sup_n(h2$n); h2$n_ordinal_both <- sup_n(h2$n_ordinal_both)
  logt(h2, "MK-6240 vs FTP stage agreement by threshold method (standard staging)"); save_tab(h2, "M_threshold_methods_h2h")
}
end_log()
