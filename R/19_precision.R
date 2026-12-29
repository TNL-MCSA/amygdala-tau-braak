# =============================================================================
# 19_precision.R — measurement precision of the alternative-staging ROIs
#   Braak II + amygdala vs Braak II, and Braak III without amygdala vs Braak III
#   (amygdala and CA1 alone shown for context). Continuous metrics only, no rare-event counts.
#   (1) Within-person precision: CU A- (baseline) with >= 2 tau scans, where true change is ~0.
#       lme(SUVR ~ years, random = ~1 | id): ICC = between / (between + within) variance;
#       within-person CV% = residual SD / mean SUVR. Participant (cluster) bootstrap, paired across ROIs.
#   (2) Cross-tracer agreement: TRIAD MK-6240 vs flortaucipir pairs (main, MNI). Pearson r (log SUVR)
#       and Spearman rho, all pairs and pairs Braak IV-negative on MK-6240. Paired bootstrap over pairs.
#   (3) Threshold precision: GMM bootstrap CI width relative to the distance between component means.
#   (4) Stage stability under threshold uncertainty: every GMM bootstrap threshold set is pushed through
#       the staging; per person, the share of resamples whose stage differs from the point-estimate stage.
#       Standard vs alternative staging, paired per person (participant bootstrap of the mean difference).
# =============================================================================
source("R/00_config.R"); source("R/functions.R")
start_log("19_precision")
suppressPackageStartupMessages(library(nlme))
ROIS <- c(braak2 = "Braak II", braak2_amyg = "Braak II + amygdala", braak3 = "Braak III",
          braak3_noamyg = "Braak III without amygdala", amyg = "Amygdala", ca1 = "CA1")
PAIRS <- list(c("braak2_amyg", "braak2"), c("braak3_noamyg", "braak3"))
pair_lab <- function(p) paste0(ROIS[p[1]], " minus ", ROIS[p[2]])
N_B <- if (QUICK_TEST) 50 else N_BOOT_BETA
q <- function(v, p) unname(quantile(v, p, na.rm = TRUE))
DIFFS <- list()

# ---- (1) within-person precision ------------------------------------------------------
vc_fit <- function(L, r) {
  s <- L[is.finite(L[[r]]), c("id", "years", r)]; names(s)[3] <- "y"
  f <- tryCatch(suppressWarnings(lme(y ~ years, random = ~ 1 | id, data = s, control = lmeControl(returnObject = TRUE))),
                error = function(e) NULL)
  if (is.null(f)) return(c(icc = NA, cv = NA, sd_w = NA, sd_b = NA))
  v <- as.numeric(VarCorr(f)[, "StdDev"]); sb <- v[1]; sw <- v[2]
  c(icc = sb^2 / (sb^2 + sw^2), cv = 100 * sw / mean(s$y), sd_w = sw, sd_b = sb)
}
for (nm in c("TRIAD_MK_main", "ADNI_main")) {
  f <- derived_path("long", nm); if (!file.exists(f)) { logp("No longitudinal data for ", nm); next }
  L <- as.data.frame(readRDS(f))
  hdr("(1) Within-person precision, CU A- with >= 2 scans:", nm)
  L <- L[L$dx_group_bl %in% "CU" & L$cl24_bl %in% 0, ]
  nsc <- table(L$id); L <- L[L$id %in% names(nsc)[nsc >= 2], ]
  ids <- unique(L$id)
  logp("Participants = ", sup_n(length(ids)), " | scans = ", sup_n(nrow(L)),
       " | follow-up (years), median of last scan = ", if (length(ids) >= SMALL_CELL) round(median(tapply(L$years, L$id, max)), 2) else NA)
  if (length(ids) < 20) { logp("Fewer than 20 participants: skipped."); next }
  rois <- intersect(names(ROIS), names(L))
  est <- sapply(rois, function(r) vc_fit(L, r))
  rows <- split(seq_len(nrow(L)), L$id)
  B <- par_lapply(seq_len(N_B), function(b) {
    set.seed(SEED + b)
    pick <- sample(names(rows), replace = TRUE)
    Lb <- L[unlist(rows[pick]), ]; Lb$id <- rep(seq_along(pick), lengths(rows[pick]))
    sapply(rois, function(r) vc_fit(Lb, r)[c("icc", "cv")])
  })
  arr <- simplify2array(B)                                    # metric x roi x boot
  tab <- data.frame(set = nm, roi = unname(ROIS[rois]), n = sup_n(length(ids)),
                    icc = est["icc", ], icc_lo = apply(arr["icc", , , drop = FALSE], 2, q, .025), icc_hi = apply(arr["icc", , , drop = FALSE], 2, q, .975),
                    within_cv_pct = est["cv", ], cv_lo = apply(arr["cv", , , drop = FALSE], 2, q, .025), cv_hi = apply(arr["cv", , , drop = FALSE], 2, q, .975),
                    sd_within = est["sd_w", ], sd_between = est["sd_b", ], row.names = NULL)
  logt(tab, "Variance components by ROI (95% CI: participant bootstrap)"); save_tab(tab, paste0("Q_within_person_precision_", nm))
  for (p in PAIRS) if (all(p %in% rois)) for (m in c("icc", "cv")) {
    dd <- arr[m, p[1], ] - arr[m, p[2], ]
    DIFFS[[length(DIFFS) + 1]] <- data.frame(set = nm, analysis = "Within-person (CU A-)",
      metric = if (m == "icc") "ICC" else "Within-person CV (%)", comparison = pair_lab(p), n = sup_n(length(ids)),
      estimate = unname(est[m, p[1]] - est[m, p[2]]), ci_lo = q(dd, .025), ci_hi = q(dd, .975),
      better_if = if (m == "icc") "higher" else "lower")
  }
}

# ---- (2) cross-tracer agreement ------------------------------------------------------
hdr("(2) Cross-tracer agreement, TRIAD MK-6240 vs flortaucipir pairs (main)")
f <- file.path(DIR_DERIVED, "h2h_pairs_main.rds")
if (file.exists(f)) {
  h2h <- readRDS(f)
  thr <- list(mk = readRDS(derived_path("thresholds", "TRIAD_MK_main")), mk_blur = readRDS(derived_path("thresholds", "TRIAD_MK_blur")))
  rois <- intersect(names(ROIS), names(h2h$av))
  ct <- list()
  for (mk in c("mk", "mk_blur")) {
    t4 <- thr[[mk]]$threshold[thr[[mk]]$roi == "braak4"]
    for (sub in c("all pairs", "MK-6240 Braak IV-negative")) {
      k <- if (sub == "all pairs") rep(TRUE, nrow(h2h$av)) else (h2h[[mk]]$braak4 <= t4) %in% TRUE
      A <- h2h[[mk]][k, ]; V <- (if (mk == "mk") h2h$av else h2h$av_blur)[k, ]; n <- nrow(A)   # same smoothing for both tracers
      lab <- if (mk == "mk") "MK-6240 unblurred" else "MK-6240 blurred"
      if (n < 20) { logp(lab, " | ", sub, ": n < 20, skipped"); next }
      rfun <- function(i) sapply(rois, function(r) c(pearson = cor(log(A[[r]][i]), log(V[[r]][i]), use = "pair"),
                                                     spearman = cor(A[[r]][i], V[[r]][i], method = "spearman", use = "pair")))
      e <- rfun(seq_len(n))
      set.seed(SEED)
      arr <- simplify2array(lapply(seq_len(N_B), function(b) rfun(sample.int(n, replace = TRUE))))
      ct[[length(ct) + 1]] <- data.frame(mk_images = lab, sample = sub, n = sup_n(n), roi = unname(ROIS[rois]),
        pearson_log = e["pearson", ], p_lo = apply(arr["pearson", , , drop = FALSE], 2, q, .025), p_hi = apply(arr["pearson", , , drop = FALSE], 2, q, .975),
        spearman = e["spearman", ], s_lo = apply(arr["spearman", , , drop = FALSE], 2, q, .025), s_hi = apply(arr["spearman", , , drop = FALSE], 2, q, .975), row.names = NULL)
      for (p in PAIRS) if (all(p %in% rois)) for (m in c("pearson", "spearman")) {
        dd <- arr[m, p[1], ] - arr[m, p[2], ]
        DIFFS[[length(DIFFS) + 1]] <- data.frame(set = paste0("TRIAD h2h (", lab, ")"), analysis = paste0("Cross-tracer, ", sub),
          metric = if (m == "pearson") "Pearson r (log SUVR)" else "Spearman rho", comparison = pair_lab(p), n = sup_n(n),
          estimate = unname(e[m, p[1]] - e[m, p[2]]), ci_lo = q(dd, .025), ci_hi = q(dd, .975), better_if = "higher")
      }
    }
  }
  if (length(ct)) { ct <- do.call(rbind, ct); logt(ct, "MK-6240 vs flortaucipir correlation by ROI (95% CI: bootstrap over pairs)")
                    save_tab(ct, "Q_cross_tracer_correlation") }
} else logp("Head-to-head pairs not found: skipped.")

# ---- (3) threshold precision and (4) stage stability -----------------------------------
STD <- BRAAK_ROIS; ALT <- c("braak1", "braak2_amyg", "braak3_noamyg", "braak4", "braak5", "braak6")
tp <- list(); stab <- list()
for (nm in c("TRIAD_MK_main", "ADNI_main", "TRIAD_MK_blur")) {
  if (!file.exists(derived_path("thresholds", nm)) || !file.exists(derived_path("staged", nm))) next
  hdr("(3)-(4) Threshold precision and stage stability:", nm)
  thr <- readRDS(derived_path("thresholds", nm)); roots <- readRDS(derived_path("threshold_boot", nm))
  r3 <- intersect(names(ROIS)[1:4], thr$roi)
  t3 <- thr[match(r3, thr$roi), ]
  tp[[nm]] <- data.frame(set = nm, roi = unname(ROIS[r3]), threshold = t3$threshold, ci_lo = t3$ci_lo, ci_hi = t3$ci_hi,
                         ci_width = t3$ci_hi - t3$ci_lo, mean_distance = t3$mu2 - t3$mu1,
                         ci_width_rel_to_distance = (t3$ci_hi - t3$ci_lo) / (t3$mu2 - t3$mu1),
                         separation_d = (t3$mu2 - t3$mu1) / sqrt(t3$sd1^2 + t3$sd2^2), root_fail_pct = t3$root_fail_pct)
  logt(tp[[nm]], "Threshold precision (CI width relative to the distance between component means: lower = more precise)")
  # (4)
  d <- readRDS(derived_path("staged", nm))
  need <- unique(c(STD, ALT))
  if (!all(need %in% names(roots))) { logp("Bootstrap thresholds missing for some staging ROIs: stability skipped."); next }
  R <- sapply(need, function(r) roots[[r]]); R <- R[stats::complete.cases(R), , drop = FALSE]
  logp("Bootstrap threshold sets with every staging ROI fitted: ", nrow(R))
  mk_thr <- function(v) data.frame(roi = need, threshold = v)
  S <- par_lapply(seq_len(nrow(R)), function(b) {
    tb <- mk_thr(R[b, ]); cbind(std = stage_with(d, tb, STD), alt = stage_with(d, tb, ALT)) })
  flip_std <- rowMeans(sapply(S, function(s) s[, "std"] != d$stage), na.rm = TRUE)
  flip_alt <- rowMeans(sapply(S, function(s) s[, "alt"] != d$stage_alt), na.rm = TRUE)
  early <- d$stage %in% c("0", "1", "2", "3")
  grp <- list(`standard stage 0-III` = early, `standard stage I-III` = d$stage %in% c("1", "2", "3"), `all participants` = !is.na(d$stage))
  for (g in names(grp)) {
    k <- which(grp[[g]] & is.finite(flip_std) & is.finite(flip_alt)); n <- length(k)
    if (n < SMALL_CELL) next
    set.seed(SEED)
    bd <- replicate(N_B, { i <- sample(k, replace = TRUE); mean(flip_alt[i]) - mean(flip_std[i]) })
    stab[[length(stab) + 1]] <- data.frame(set = nm, participants = g, n = sup_n(n),
      mean_flip_pct_std = 100 * mean(flip_std[k]), mean_flip_pct_alt = 100 * mean(flip_alt[k]),
      alt_minus_std_pct = 100 * (mean(flip_alt[k]) - mean(flip_std[k])), ci_lo = 100 * q(bd, .025), ci_hi = 100 * q(bd, .975))
    if (g == "standard stage 0-III")
      DIFFS[[length(DIFFS) + 1]] <- data.frame(set = nm, analysis = "Stage stability (threshold bootstrap), stage 0-III",
        metric = "Stage changes (% of resamples)", comparison = "Alternative minus standard staging", n = sup_n(n),
        estimate = 100 * (mean(flip_alt[k]) - mean(flip_std[k])), ci_lo = 100 * q(bd, .025), ci_hi = 100 * q(bd, .975), better_if = "lower")
  }
  bys <- do.call(rbind, lapply(as.character(0:6), function(st) { k <- which(d$stage %in% st); n <- length(k)
    data.frame(set = nm, standard_stage = st, n = sup_n(n),
               mean_flip_pct_std = if (n >= SMALL_CELL) 100 * mean(flip_std[k], na.rm = TRUE) else NA,
               mean_flip_pct_alt = if (n >= SMALL_CELL) 100 * mean(flip_alt[k], na.rm = TRUE) else NA) }))
  logt(bys, "Stage changes under threshold uncertainty, by standard point stage"); save_tab(bys, paste0("Q_stage_stability_by_stage_", nm))
}
if (length(tp)) save_tab(do.call(rbind, tp), "Q_threshold_precision")
if (length(stab)) { stab <- do.call(rbind, stab); logt(stab, "Stage stability under threshold uncertainty (paired, participant bootstrap)")
                    save_tab(stab, "Q_stage_stability_threshold_bootstrap") }

# ---- summary of paired differences + figure ------------------------------------------
if (length(DIFFS)) {
  D <- do.call(rbind, DIFFS)
  D$favours <- with(D, ifelse(ci_lo > 0 | ci_hi < 0,
                     ifelse((estimate > 0) == (better_if == "higher"), "alternative ROI / staging", "standard ROI / staging"), "neither (CI includes 0)"))
  logt(D, "PRECISION SUMMARY: alternative minus standard (95% CI)"); save_tab(D, "Q_precision_summary")
  Fd <- D[D$comparison != pair_lab(PAIRS[[2]]) & D$metric %in% c("ICC", "Pearson r (log SUVR)", "Stage changes (% of resamples)"), ]
  if (nrow(Fd)) {
    Fd$label <- paste0(Fd$set, " | ", Fd$analysis)
    Fd$metric <- factor(Fd$metric, levels = c("ICC", "Pearson r (log SUVR)", "Stage changes (% of resamples)"),
                        labels = c("Within-person ICC\n(higher = better)", "MK-6240 vs FTP r\n(higher = better)", "Stage changes, % resamples\n(lower = better)"))
    p <- ggplot(Fd, aes(estimate, label)) + geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
      geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi), height = 0.2) + geom_point(size = 1.6) +
      facet_wrap(~ metric, scales = "free", ncol = 1) +
      labs(x = "Alternative minus standard (95% CI)", y = NULL) +
      theme_pub(8)
    save_fig(p, "FigureS_precision_alternative_vs_standard", 6.5, 5.5)
  }
}
end_log()
