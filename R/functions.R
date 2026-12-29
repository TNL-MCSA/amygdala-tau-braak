# =============================================================================
# functions.R — shared helpers and analysis functions (sourced by every script)
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(mclust)
  library(pROC)
  library(effectsize)
  library(ggplot2)
  library(patchwork)
})

for (d in c(DIR_TABLES, DIR_FIGS, DIR_LOGS, DIR_DERIVED, DIR_PANELS)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

# ---- Parallel helper: every bootstrap sets its own seed, so results do not depend on cores
n_cores <- function() getOption("amyg.cores", N_CORES)
par_lapply <- function(X, FUN, ...) {
  if (n_cores() > 1 && length(X) > 1 && .Platform$OS.type == "unix")
    parallel::mclapply(X, FUN, ..., mc.cores = min(n_cores(), length(X)), mc.preschedule = FALSE)
  else lapply(X, FUN, ...)
}

# ---- Logging ------------------------------------------------------------------
.log_con <- NULL
start_log <- function(name) {
  f <- file.path(DIR_LOGS, paste0(name, ".log"))
  .log_con <<- file(f, open = "wt")
  sink(.log_con, split = TRUE)
  cat("=====", name, "|", format(Sys.time(), "%Y-%m-%d %H:%M"), "| DATA_MODE =", DATA_MODE,
      "| QUICK_TEST =", QUICK_TEST, "=====\n")
}
end_log <- function() {
  w <- warnings()
  if (length(w)) { cat("\n--- R warnings ---\n"); print(w) }
  cat("\n===== done", format(Sys.time(), "%H:%M"), "=====\n")
  sink(); close(.log_con)
}
hdr  <- function(...) cat("\n##", ..., "\n")
logp <- function(...) cat(..., "\n", sep = "")
logt <- function(df, title = NULL) {           # print an aggregate table
  if (!is.null(title)) cat("\n--", title, "--\n")
  print(as.data.frame(df), row.names = FALSE, digits = 4)
}

# Fails hard on real data, warns on synthetic.
check <- function(ok, msg) {
  if (isTRUE(ok)) { logp("[CHECK OK]   ", msg); return(invisible(TRUE)) }
  logp("[CHECK FAIL] ", msg)
  if (DATA_MODE == "real") stop("Check failed: ", msg, call. = FALSE)
  invisible(FALSE)
}

# ---- Small-cell suppression ------------------------------------------------------
sup_n <- function(n) ifelse(is.na(n), NA_character_,
                            ifelse(SUPPRESS_SMALL_COUNTS & n > 0 & n < SMALL_CELL, paste0("<", SMALL_CELL), as.character(n)))
# n (%) with suppression
n_pct <- function(k, n) ifelse(SUPPRESS_SMALL_COUNTS & k > 0 & k < SMALL_CELL, paste0("<", SMALL_CELL),
                               sprintf("%d (%.1f%%)", k, 100 * k / n))
# Category table with small categories merged, as counts
cat_table <- function(x, name = "value") {
  tb <- table(addNA(as.character(x), ifany = TRUE), useNA = "no")
  df <- data.frame(level = names(tb), n = as.integer(tb), stringsAsFactors = FALSE)
  df$level[is.na(df$level)] <- "<missing>"
  small <- df$n < SMALL_CELL & SUPPRESS_SMALL_COUNTS
  if (any(small)) df <- rbind(df[!small, ], data.frame(level = "other (<5 each)", n = sum(df$n[small])))
  df$n <- sup_n(df$n); names(df)[1] <- name; df
}
num_summary <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < SMALL_CELL) return(c(n = length(x), min = NA, q1 = NA, median = NA, q3 = NA, max = NA))
  # min/max replaced by p01/p99 so no single person's value is printed
  c(n = length(x), p01 = unname(quantile(x, .01)), q1 = unname(quantile(x, .25)),
    median = median(x), q3 = unname(quantile(x, .75)), p99 = unname(quantile(x, .99)))
}

# ---- Saving -----------------------------------------------------------------------
save_tab <- function(df, name) {
  f <- file.path(DIR_TABLES, paste0(name, ".csv"))
  fwrite(as.data.frame(df), f)
  logp("  saved table: ", f)
  invisible(f)
}
# Figures: TIFF only, LZW, 300 dpi, at most 6.5 x 9 in (portrait) or 9 x 6.5 in (landscape); aspect ratio kept
FIG_DPI <- 600; FIG_SHORT <- 6.5; FIG_LONG <- 9   # 600 dpi: journal standard for figures combining text, lines and colour
# ---- Publication theme: no frames, no grid, no strip boxes, no in-figure legend (legends go to text) ----
theme_pub <- function(base_size = 8) {
  theme_classic(base_size = base_size) +
    theme(strip.background = element_blank(), strip.text = element_text(face = "bold", size = base_size + 0.5),
          panel.grid = element_blank(), panel.border = element_blank(),
          axis.line = element_line(linewidth = 0.3, colour = "grey25"), axis.ticks = element_line(linewidth = 0.3, colour = "grey25"),
          axis.text = element_text(colour = "black"), axis.title = element_text(face = "bold"),
          plot.title = element_text(face = "bold", size = base_size + 1, hjust = 0.5),
          plot.caption = element_blank(),
          legend.position = "top", legend.justification = "left", legend.title = element_blank(),
          legend.key.size = unit(0.35, "cm"), legend.text = element_text(size = base_size - 0.5),
          legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(0.1, "cm"), legend.background = element_blank(),
          plot.tag = element_text(face = "bold", size = 10))
}
theme_tiles <- function(base_size = 8) theme_pub(base_size) + theme(axis.line = element_blank(), axis.ticks = element_blank())

# ---- Final figure names (main: Figure1-5; supplement: FigureS1-S23). Prefix rules, longest first. ----
FIG_RENAME <- c(
  # ---- main figures (storyline 2026-11-23: staging 1-4, clinical correlates 5; Figure 6 dropped 2026-12-29) ----
  "Figure1_regions_by_braak_stage"                       = "Figure1_regional_tau_by_braak_stage",
  "FigureS_amygdala_subregions_by_braak_stage"           = "Figure2_amygdala_subregions_by_braak_stage",
  "FigureS_EBM_with_lingual"                             = "Figure3_event_based_model",
  "Figure_alternative_staging"                           = "Figure4_alternative_staging",
  # Figure 5 (associations) is assembled in 25_figure_assembly.R (Figure 6 dropped 2026-12-29)
  # ---- supplement (S1 = subregion masks, tools/figure_amygdala_masks.py) ----
  "FigureS_regions_by_braak_stage_"                      = "FigureS2_regions_by_braak_stage_",
  "Figure_clinical_by_stage_boxplots_both"               = "FigureS3_clinical_by_stage",
  "FigureS_associations_forest_subregions"               = "FigureS4_associations_subregions")   # h2h figure dropped 2026-12-29
# Panels: saved as ggplot objects only (derived/panels/), assembled into main figures by 25_figure_assembly.R
FIG_PANELS <- c("Figure2_associations_forest", "Figure4C_shared_vs_unique_variance", "FigureS25_shared_vs_unique_variance_amygdala_subregions")
# Cut from the supplement (2026-11-23): numbers stay in the tables; the plot objects are still saved in derived/panels/
FIG_CUT <- c("Figure2_EBM_positional_variance", "S_EBM_positional_variance_TRIAD_blur", "FigureS_regions_by_braak_stage_alternative_staging",
             "FigureS_gmm_thresholds_across_cohorts", "FigureS_gmm_sample_size_stability", "FigureS_clinical_change_by_baseline_stage",
             "FigureS_stage_stability_first_vs_last_visit", "FigureS_associations_forest_ADcontinuum", "FigureS_ROC_",
             "FigureS_heatmap_standard_vs_alternative_staging", "FigureS_h2h_MK", "FigureS_precision_alternative_vs_standard",
             "FigureS_clinical_by_stage_standard_vs_alternative", "FigureS24_shared_vs_unique_variance_MTL",
             "FigureS_regions_by_braak_stage_ADNI_adni3", "FigureS27_h2h_shared_vs_unique_variance",   # 2026-11-25
             "FigureS_regions_by_braak_stage_ADNI_qcsens", "FigureS_regions_by_braak_stage_TRIAD_MK_qcsens")
fig_final_name <- function(name) {
  for (k in names(FIG_RENAME)[order(-nchar(names(FIG_RENAME)))]) if (startsWith(name, k)) return(paste0(FIG_RENAME[[k]], substring(name, nchar(k) + 1)))
  name
}
# legend = text for the figure legend (colour keys, symbols); written next to the figure and gathered in FIGURE_LEGENDS.txt
save_fig <- function(p, name, width, height, legend = NULL) {
  dir.create(DIR_PANELS, showWarnings = FALSE, recursive = TRUE)
  saveRDS(list(p = p, width = width, height = height, legend = legend), file.path(DIR_PANELS, paste0(name, ".rds")))
  if (name %in% FIG_PANELS) { logp("  saved panel (assembled in 25_figure_assembly.R): ", name); return(invisible()) }
  if (any(startsWith(name, FIG_CUT))) { logp("  figure cut from the paper (tables kept): ", name); return(invisible()) }
  name <- fig_final_name(name)
  s <- min(1, FIG_LONG / max(width, height), FIG_SHORT / min(width, height))
  w <- width * s; h <- height * s
  tiff_f <- file.path(DIR_FIGS, paste0(name, ".tiff"))
  if (!is.null(legend)) { dir.create(file.path(DIR_FIGS, "legends"), showWarnings = FALSE, recursive = TRUE)
                          writeLines(c(name, strwrap(legend, 110), ""), file.path(DIR_FIGS, "legends", paste0(name, ".txt"))) }
  dev <- if (requireNamespace("ragg", quietly = TRUE)) ragg::agg_tiff else "tiff"   # ragg: high-quality anti-aliasing of text and lines
  ggsave(tiff_f, p, width = w, height = h, dpi = FIG_DPI, compression = "lzw", bg = "white", device = dev)
  logp("  saved figure: ", tiff_f, sprintf(" (%.2f x %.2f in, %d dpi, LZW)", w, h, FIG_DPI))
}
wilson <- function(k, n, z = 1.96) {
  if (!is.finite(n) || n == 0) return(c(NA, NA))
  p <- k / n; den <- 1 + z^2 / n; ctr <- (p + z^2 / (2 * n)) / den
  hw <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / den
  c(ctr - hw, ctr + hw)
}
derived_path <- function(...) file.path(DIR_DERIVED, paste0(paste(..., sep = "_"), ".rds"))

# ---- Parsing ------------------------------------------------------------------------
as_lgl <- function(x) {
  if (is.logical(x)) return(x)
  y <- toupper(trimws(as.character(x)))
  out <- rep(NA, length(y)); out[y %in% c("TRUE", "T", "1")] <- TRUE; out[y %in% c("FALSE", "F", "0")] <- FALSE
  out
}
# "3: minimal anxiety" -> 3. Returns list(value, n_text_parsed, n_unparseable)
parse_score <- function(x) {
  if (is.numeric(x)) return(list(value = x, n_text = 0L, n_bad = 0L))
  s <- trimws(as.character(x)); s[s == ""] <- NA
  has_colon <- !is.na(s) & grepl(":", s, fixed = TRUE)
  s2 <- ifelse(has_colon, sub(":.*$", "", s), s)
  v <- suppressWarnings(as.numeric(s2))
  list(value = v, n_text = sum(has_colon), n_bad = sum(!is.na(s) & is.na(v)))
}

# =============================================================================
# A. Gaussian-mixture thresholds
# =============================================================================
order_components <- function(mu, sd, pro) { o <- order(mu); list(mu = mu[o], sd = sd[o], pro = pro[o]) }

# Equal weighted densities between the two component means.
gmm_root <- function(mu, sd, pro) {
  f <- function(x) pro[1] * dnorm(x, mu[1], sd[1]) - pro[2] * dnorm(x, mu[2], sd[2])
  lo <- f(mu[1]); hi <- f(mu[2])
  if (!is.finite(lo) || !is.finite(hi) || lo * hi > 0) return(NA_real_)
  tryCatch(uniroot(f, lower = mu[1], upper = mu[2], tol = 1e-9)$root, error = function(e) NA_real_)
}

fit_gmm_threshold <- function(x, roi, nboot = N_BOOT_GMM, seed = SEED) {
  x <- x[is.finite(x)]
  out <- data.frame(roi = roi, n = length(x), mu1 = NA, mu2 = NA, sd1 = NA, sd2 = NA,
                    pro1 = NA, pro2 = NA, threshold = NA, ci_lo = NA, ci_hi = NA,
                    n_boot = nboot, n_root_fail = NA, root_fail_pct = NA,
                    between_means = NA, unstable = NA, note = "")
  if (length(x) < MIN_N_MODEL) { out$note <- "n < 30: not fitted"; return(out) }
  fit <- tryCatch(Mclust(x, G = 2, modelNames = "V", verbose = FALSE), error = function(e) NULL)
  if (is.null(fit)) { out$note <- "Mclust failed"; return(out) }
  p <- order_components(fit$parameters$mean, sqrt(fit$parameters$variance$sigmasq), fit$parameters$pro)
  thr <- gmm_root(p$mu, p$sd, p$pro)
  set.seed(seed)
  bt <- tryCatch(MclustBootstrap(fit, nboot = nboot, type = "bs", verbose = FALSE), error = function(e) NULL)
  roots <- rep(NA_real_, nboot)
  if (!is.null(bt)) for (b in seq_len(nboot)) {
    pb <- order_components(bt$mean[b, 1, ], sqrt(bt$variance[b, 1, 1, ]), bt$pro[b, ])
    if (all(is.finite(c(pb$mu, pb$sd, pb$pro))) && all(pb$sd > 0)) roots[b] <- gmm_root(pb$mu, pb$sd, pb$pro)
  }
  ci <- if (sum(is.finite(roots)) >= 10) quantile(roots, c(.025, .975), na.rm = TRUE) else c(NA, NA)
  out[, c("mu1", "mu2", "sd1", "sd2", "pro1", "pro2")] <- c(p$mu, p$sd, p$pro)
  out$threshold <- thr; out$ci_lo <- ci[1]; out$ci_hi <- ci[2]
  out$n_root_fail <- sum(!is.finite(roots)); out$root_fail_pct <- 100 * out$n_root_fail / nboot
  out$between_means <- is.finite(thr) && thr > p$mu[1] && thr < p$mu[2]
  out$unstable <- out$root_fail_pct > 10 || !is.finite(thr) ||
    (is.finite(ci[1]) && (ci[2] - ci[1]) > (p$mu[2] - p$mu[1]))
  if (!is.finite(thr)) out$note <- "no root between component means"
  attr(out, "roots") <- roots
  out
}

run_A <- function(set_name, d, rois = GMM_ROIS) {
  hdr("A. Gaussian-mixture thresholds —", set_name)
  fits <- par_lapply(rois, function(r) fit_gmm_threshold(d[[r]], r))
  saveRDS(setNames(lapply(fits, function(f) attr(f, "roots")), rois), derived_path("threshold_boot", set_name))
  res <- do.call(rbind, fits)
  res$set <- set_name
  logt(res[, c("roi", "n", "mu1", "mu2", "threshold", "ci_lo", "ci_hi", "root_fail_pct", "between_means", "unstable", "note")])
  fitted <- is.finite(res$threshold)
  check(all(res$between_means[fitted] %in% TRUE), paste0(set_name, ": all fitted thresholds lie between component means"))
  if (any(!fitted)) logp("  NOT FITTED / NO ROOT (not used): ", paste(res$roi[!fitted], " (", res$note[!fitted], ")", sep = "", collapse = ", "))
  if (any(res$unstable %in% TRUE)) logp("  UNSTABLE fits: ", paste(res$roi[res$unstable %in% TRUE], collapse = ", "))
  saveRDS(res, derived_path("thresholds", set_name))
  save_tab(res, paste0("A_thresholds_", set_name))
  res
}

# =============================================================================
# B. Braak staging
# =============================================================================
stage_label <- function(pos) {             # pos: logical matrix n x 6 (I..VI)
  apply(pos, 1, function(p) {
    if (anyNA(p)) return(NA_character_)
    if (!any(p)) return("0")
    k <- sum(p)
    if (all(p[seq_len(k)]) && !any(p[-seq_len(k)])) return(as.character(k))
    if (p[2] && !any(p[-2])) return("DH")
    if (p[1] && !p[2] && any(p[3:6])) return("DHS")
    "D"
  })
}
STAGE_LEVELS <- c(as.character(0:6), "DH", "DHS", "D")

stage_with <- function(d, thr, rois) {
  t <- setNames(thr$threshold, thr$roi)[rois]
  pos <- sapply(seq_along(rois), function(i) d[[rois[i]]] > t[i])
  pos <- matrix(pos, ncol = 6)
  stage_label(pos)
}

run_B <- function(set_name, d, thr, block_unstable = FALSE) {
  hdr("B. Braak staging —", set_name)
  std_rois <- BRAAK_ROIS
  alt_rois <- c("braak1", "braak2_amyg", "braak3_noamyg", "braak4", "braak5", "braak6")
  needed <- unique(c(std_rois, alt_rois))
  unst <- if (block_unstable) setNames(thr$unstable, thr$roi)[needed] %in% TRUE else FALSE
  bad <- needed[!is.finite(setNames(thr$threshold, thr$roi)[needed]) | unst]
  can_std <- !any(std_rois %in% bad); can_alt <- !any(alt_rois %in% bad)
  if (length(bad)) logp("  Thresholds missing or unstable (not used for staging): ", paste(bad, collapse = ", "))
  d$stage     <- if (can_std) stage_with(d, thr, std_rois) else NA_character_
  d$stage_alt <- if (can_alt) stage_with(d, thr, alt_rois) else NA_character_
  for (v in c("stage", "stage_alt")) {
    lab <- d[[v]]
    n_unstaged <- sum(is.na(lab))
    logp("  [", v, "] not staged (missing Braak ROI or no usable thresholds): ", sup_n(n_unstaged))
    check(all(is.na(lab) | lab %in% STAGE_LEVELS),
          paste0(set_name, " ", v, ": every staged participant has exactly one valid label"))
  }
  tab <- data.frame(stage = STAGE_LEVELS,
                    n_standard = sapply(STAGE_LEVELS, function(s) sum(d$stage == s, na.rm = TRUE)),
                    n_alternative = sapply(STAGE_LEVELS, function(s) sum(d$stage_alt == s, na.rm = TRUE)))
  tab <- rbind(tab, data.frame(stage = "not staged", n_standard = sum(is.na(d$stage)), n_alternative = sum(is.na(d$stage_alt))))
  tab$pct_standard <- round(100 * tab$n_standard / nrow(d), 1)
  tab$pct_alternative <- round(100 * tab$n_alternative / nrow(d), 1)
  tab$n_standard <- sup_n(tab$n_standard); tab$n_alternative <- sup_n(tab$n_alternative)
  tab$pct_standard[tab$n_standard == "<5"] <- NA; tab$pct_alternative[tab$n_alternative == "<5"] <- NA
  tab$set <- set_name
  logt(tab, "Stage distribution")
  save_tab(tab, paste0("B_stage_distribution_", set_name))

  if (can_std && can_alt) {
    ct <- table(standard = factor(d$stage, STAGE_LEVELS), alternative = factor(d$stage_alt, STAGE_LEVELS))
    ctd <- as.data.frame.matrix(ct); ctd[] <- lapply(ctd, sup_n)
    ctd <- cbind(standard = rownames(ctd), ctd)
    logt(ctd, "Cross-table standard (rows) x alternative (columns)")
    save_tab(ctd, paste0("B_stage_crosstab_", set_name))
    both <- !is.na(d$stage) & !is.na(d$stage_alt)
    num <- function(s) suppressWarnings(as.integer(s))
    s1 <- num(d$stage[both]); s2 <- num(d$stage_alt[both])
    recl <- data.frame(
      set = set_name, n_staged_both = sum(both),
      same = sum(d$stage[both] == d$stage_alt[both]),
      changed = sum(d$stage[both] != d$stage_alt[both]),
      higher_in_alt = sum(!is.na(s1) & !is.na(s2) & s2 > s1),
      lower_in_alt = sum(!is.na(s1) & !is.na(s2) & s2 < s1),
      ordinal_to_discordant = sum(!is.na(s1) & is.na(s2)),
      discordant_to_ordinal = sum(is.na(s1) & !is.na(s2)),
      discordant_type_change = sum(is.na(s1) & is.na(s2) & d$stage[both] != d$stage_alt[both]))
    recl$pct_changed <- round(100 * recl$changed / recl$n_staged_both, 1)
    cols <- setdiff(names(recl), c("set", "pct_changed"))
    recl[cols] <- lapply(recl[cols], sup_n)
    logt(recl, "Reclassification standard -> alternative")
    save_tab(recl, paste0("B_reclassification_", set_name))
  }
  d
}

# =============================================================================
# C. z-scores and stage analyses
# =============================================================================
add_z <- function(d, thr, regions = c(MAIN_REGIONS, SUB_REGIONS), stage_var = "stage") {
  ref <- d[[stage_var]] %in% "0"
  zinfo <- data.frame(region = regions, n_stage0 = sum(ref), mean0 = NA, sd0 = NA,
                      thr_suvr = NA, thr_lo_suvr = NA, thr_hi_suvr = NA, thr_z = NA, thr_lo_z = NA, thr_hi_z = NA,
                      unstable = NA)
  for (i in seq_along(regions)) {
    r <- regions[i]; m <- mean(d[[r]][ref], na.rm = TRUE); s <- sd(d[[r]][ref], na.rm = TRUE)
    d[[paste0("z_", r)]] <- (d[[r]] - m) / s
    tr <- thr[thr$roi == r, ]
    zinfo[i, c("mean0", "sd0", "thr_suvr", "thr_lo_suvr", "thr_hi_suvr")] <- c(m, s, tr$threshold, tr$ci_lo, tr$ci_hi)
    zinfo[i, c("thr_z", "thr_lo_z", "thr_hi_z")] <- (c(tr$threshold, tr$ci_lo, tr$ci_hi) - m) / s
    zinfo$unstable[i] <- tr$unstable
  }
  attr(d, "zinfo") <- zinfo
  d
}

fit_lm_term <- function(formula, data, term) {
  fit <- tryCatch(lm(formula, data = data), error = function(e) NULL)
  if (is.null(fit)) return(c(est = NA, lo = NA, hi = NA, p = NA))
  co <- summary(fit)$coefficients
  if (!term %in% rownames(co)) return(c(est = NA, lo = NA, hi = NA, p = NA))
  ci <- confint(fit)[term, ]
  c(est = co[term, 1], lo = ci[1], hi = ci[2], p = co[term, 4])
}

covars_formula <- function(extra = NULL) paste(c("age", "sex", "educ", extra), collapse = " + ")

compare_stages <- function(d, region, from, to, stage_var = "stage", extra_cov = NULL) {
  zc <- paste0("z_", region)
  vars <- c(zc, "age", "sex", "educ", extra_cov)
  s <- d[d[[stage_var]] %in% c(from, to), , drop = FALSE]
  s <- s[complete.cases(s[, vars]), , drop = FALSE]
  s[] <- lapply(s, function(v) if (is.factor(v)) droplevels(v) else v)
  extra_cov <- drop_flat_covs(s, extra_cov)
  s$grp <- factor(ifelse(s[[stage_var]] == to, "hi", "lo"), levels = c("lo", "hi"))
  n1 <- sum(s$grp == "lo"); n2 <- sum(s$grp == "hi")
  out <- data.frame(region = unname(REGION_LABELS[region]), comparison = paste0("Braak ", to, " vs ", from),
                    n_lower = sup_n(n1), n_higher = sup_n(n2), mean_z_lower = NA, mean_z_higher = NA,
                    adj_diff = NA, adj_lo = NA, adj_hi = NA, p_lm = NA,
                    welch_t = NA, welch_df = NA, p_welch = NA, note = "")
  if (n1 < SMALL_CELL || n2 < SMALL_CELL) { out$note <- "group n < 5: not tested"; return(out) }
  if (n1 >= SMALL_CELL) out$mean_z_lower <- mean(s[[zc]][s$grp == "lo"])
  if (n2 >= SMALL_CELL) out$mean_z_higher <- mean(s[[zc]][s$grp == "hi"])
  f <- as.formula(paste(zc, "~ grp +", covars_formula(extra_cov)))
  r <- fit_lm_term(f, s, "grphi")
  out[, c("adj_diff", "adj_lo", "adj_hi", "p_lm")] <- r
  w <- tryCatch(t.test(s[[zc]][s$grp == "hi"], s[[zc]][s$grp == "lo"], var.equal = FALSE), error = function(e) NULL)
  if (!is.null(w)) out[, c("welch_t", "welch_df", "p_welch")] <- c(w$statistic, w$parameter, w$p.value)
  out
}

crossing_table <- function(d, regions, stage_var = "stage") {
  zinfo <- attr(d, "zinfo")
  rows <- list(); summ <- list()
  for (r in regions) {
    zi <- zinfo[zinfo$region == r, ]
    t_suvr <- zi$thr_suvr
    tb <- do.call(rbind, lapply(as.character(0:6), function(s) {
      x <- d[d[[stage_var]] %in% s, ]
      v <- x[[r]][is.finite(x[[r]])]; z <- x[[paste0("z_", r)]][is.finite(x[[r]])]
      n <- length(v)
      data.frame(region = unname(REGION_LABELS[r]), stage = s, n = n,
                 n_pos = sum(v > t_suvr), prop_pos = if (n) mean(v > t_suvr) else NA,
                 prop_pos_lo = wilson(sum(v > t_suvr), n)[1], prop_pos_hi = wilson(sum(v > t_suvr), n)[2],
                 median_z = if (n) median(z) else NA,
                 mean_z = if (n) mean(z) else NA,
                 mean_z_lo = if (n > 1) mean(z) - qt(.975, n - 1) * sd(z) / sqrt(n) else NA,
                 mean_z_hi = if (n > 1) mean(z) + qt(.975, n - 1) * sd(z) / sqrt(n) else NA,
                 thr_z = zi$thr_z)
    }))
    ok <- tb$n >= SMALL_CELL
    # Crossing = first stage (n >= 5) where > 50% are above threshold (equivalently, median above threshold)
    cross <- tb$stage[ok & tb$prop_pos > 0.5][1]
    skipped <- tb$stage[!ok & (is.na(cross) | as.integer(tb$stage) < as.integer(cross))]
    if (SUPPRESS_SMALL_COUNTS) tb$n_pos <- ifelse(tb$n < SMALL_CELL, NA, tb$n_pos)
    tb$prop_pos[!ok] <- NA; tb$median_z[!ok] <- NA; tb$prop_pos_lo[!ok] <- NA; tb$prop_pos_hi[!ok] <- NA
    tb$mean_z[!ok] <- NA; tb$mean_z_lo[!ok] <- NA; tb$mean_z_hi[!ok] <- NA
    tb$n_pos <- sup_n(tb$n_pos); tb$n <- sup_n(tb$n)
    rows[[r]] <- tb
    summ[[r]] <- data.frame(region = unname(REGION_LABELS[r]), thr_z = zi$thr_z, thr_unstable = zi$unstable,
                            crossing_stage = ifelse(is.na(cross), "none", cross),
                            note = if (length(skipped)) paste0("stage(s) ", paste(skipped, collapse = ","), " not evaluable (n < 5)") else "")
  }
  list(by_stage = do.call(rbind, rows), summary = do.call(rbind, summ))
}

run_C <- function(set_name, d, thr, stage_var = "stage", extra_cov = NULL, tag = "") {
  hdr("C. Regions across Braak stages —", set_name, if (stage_var == "stage_alt") "(ALTERNATIVE staging)" else "", tag)
  if (all(is.na(d[[stage_var]]))) { logp("  No staging available: section C skipped."); return(invisible(NULL)) }
  d <- add_z(d, thr, regions = GMM_ROIS, stage_var = stage_var)
  zi <- attr(d, "zinfo"); zi$set <- set_name
  ref <- d[[stage_var]] %in% "0"
  zm <- sapply(GMM_ROIS, function(r) c(mean = mean(d[[paste0("z_", r)]][ref], na.rm = TRUE),
                                                           sd = sd(d[[paste0("z_", r)]][ref], na.rm = TRUE)))
  check(all(abs(zm["mean", ]) < 1e-8) && all(abs(zm["sd", ] - 1) < 1e-8),
        paste0(set_name, ": z of stage 0 has mean 0 / SD 1 (n stage 0 = ", sup_n(sum(ref)), ")"))
  sfx <- paste0(set_name, if (stage_var == "stage_alt") "_altstaging" else "", tag)
  save_tab(zi, paste0("C_zscore_reference_", sfx))
  cmp <- do.call(rbind, lapply(c(MAIN_REGIONS, SUB_REGIONS), function(r) rbind(
    compare_stages(d, r, "1", "2", stage_var, extra_cov),
    compare_stages(d, r, "2", "3", stage_var, extra_cov))))
  cmp$set <- set_name
  logt(cmp[, c("region", "comparison", "n_lower", "n_higher", "adj_diff", "p_lm", "welch_t", "p_welch", "note")], "Stage comparisons (z units)")
  save_tab(cmp, paste0("C_stage_comparisons_", sfx))
  cr <- crossing_table(d, c(MAIN_REGIONS, SUB_REGIONS), stage_var)
  cr$by_stage$set <- set_name; cr$summary$set <- set_name
  logt(cr$summary, "Crossing positivity")
  logt(cr$by_stage[cr$by_stage$region %in% REGION_LABELS[c(MAIN_REGIONS, SUB_REGIONS)], c("region", "stage", "n", "prop_pos", "prop_pos_lo", "prop_pos_hi", "median_z", "thr_z")],
       "Share above threshold (Wilson 95% CI) and median z by stage")
  save_tab(cr$by_stage, paste0("C_positivity_by_stage_", sfx))
  save_tab(cr$summary, paste0("C_crossing_summary_", sfx))
  attr(d, "stage_comparisons") <- cmp
  attr(d, "crossing") <- cr$summary
  invisible(d)
}

# Figure 1 panel data (regions = main or subregions)
fig1_data <- function(d, cohort_label, stage_var = "stage", regions = MAIN_REGIONS) {
  zi <- attr(d, "zinfo"); cohort_label <- unname(cohort_label)
  s <- d[d[[stage_var]] %in% as.character(0:6), ]
  grp <- ifelse(s$dx_group %in% "CU", "CU",   # 2026-12-29: MBI colouring dropped (MBI classification removed)
         ifelse(s$dx_group %in% c("CI A+", "CI A-"), s$dx_group, "Other / unclassified"))
  pts <- do.call(rbind, lapply(regions, function(r) data.frame(
    cohort = cohort_label, region = unname(REGION_LABELS[r]), stage = as.integer(s[[stage_var]]),
    z = s[[paste0("z_", r)]], group = grp)))
  pts <- pts[is.finite(pts$z), ]
  summ <- do.call(rbind, lapply(split(pts, list(pts$region, pts$stage), drop = TRUE), function(x) {
    n <- nrow(x); if (n < SMALL_CELL) return(NULL)
    z <- sort(x$z); k <- max(1, qbinom(.025, n, .5)); j <- min(n, n - k + 1)   # distribution-free 95% CI of the median
    data.frame(cohort = cohort_label, region = x$region[1], stage = x$stage[1], mean = median(z), lo = z[k], hi = z[j])
  }))
  thr <- data.frame(cohort = cohort_label, region = unname(REGION_LABELS[zi$region]), thr = zi$thr_z,
                    lo = zi$thr_lo_z, hi = zi$thr_hi_z)
  thr <- thr[thr$region %in% REGION_LABELS[regions], ]
  list(pts = pts, summ = summ, thr = thr, regions = regions,
       n_other = sum(grp == "Other / unclassified"))
}

plot_fig1 <- function(fd_list, caption_extra = "") {
  pts  <- do.call(rbind, lapply(fd_list, `[[`, "pts"))
  summ <- do.call(rbind, lapply(fd_list, `[[`, "summ"))
  thr  <- do.call(rbind, lapply(fd_list, `[[`, "thr"))
  lev_c <- unique(pts$cohort); rl <- unname(REGION_LABELS[fd_list[[1]]$regions])
  for (nm in c("pts", "summ", "thr")) {
    x <- get(nm); x$cohort <- factor(x$cohort, lev_c); x$region <- factor(x$region, rl); assign(nm, x)
  }
  pts$group <- factor(pts$group, c("CU", "CI A+", "CI A-", "Other / unclassified"))
  other <- paste(sapply(fd_list, function(f) paste0(f$pts$cohort[1], " ", sup_n(f$n_other))), collapse = "; ")
  FIG1_LEGEND <<- paste0("Points: participants (blue = CU; red = CI A+; purple = CI A-; grey = other/unclassified). ",
                          "Black: median and distribution-free 95% CI per stage (stages with n >= 5). ",
                          "Dashed line: Gaussian-mixture positivity threshold; shaded band: bootstrap 95% CI. ",
                          "A+/A-: centiloid >= / < ", CL_CUTOFF, ". Other/unclassified: ", other, ". ", caption_extra)
  one <- function(co) {
    sel <- function(x) x[x$cohort == co, ]
    ggplot(sel(pts), aes(stage, z)) +
      geom_rect(data = sel(thr), aes(xmin = -Inf, xmax = Inf, ymin = lo, ymax = hi), inherit.aes = FALSE, fill = "grey85", alpha = 0.6) +
      geom_hline(data = sel(thr), aes(yintercept = thr), linetype = "dashed", linewidth = 0.3) +
      geom_jitter(aes(colour = group), width = 0.18, height = 0, size = 0.6, alpha = 0.45) +
      geom_line(data = sel(summ), aes(stage, mean), inherit.aes = FALSE, linewidth = 0.6) +
      geom_pointrange(data = sel(summ), aes(stage, mean, ymin = lo, ymax = hi), inherit.aes = FALSE, size = 0.25, linewidth = 0.7, fatten = 2.5) +
      facet_wrap(~ region, nrow = 1, scales = "free_y") +
      scale_x_continuous(breaks = 0:6, labels = c("0", "I", "II", "III", "IV", "V", "VI"), limits = c(-0.4, 6.4)) +
      scale_colour_manual(values = c("CU" = "#2E86C1", "CI A+" = "#C0392B",
                                     "CI A-" = "#7D3C98", "Other / unclassified" = "grey65"), drop = TRUE) +
      labs(x = "Braak stage", y = paste0(co, "\nTau SUVR (z vs Braak 0)"), colour = NULL) +
      theme_pub(9) + theme(panel.spacing = unit(0.8, "lines"))
  }
  wrap_plots(lapply(levels(pts$cohort), one), ncol = 1) + plot_layout(guides = "collect") &
    guides(colour = guide_legend(nrow = 1, override.aes = list(size = 2, alpha = 1))) & theme(legend.position = "top")
}

# =============================================================================
# D. Associations
# =============================================================================
# Fast standardised beta of `x` (same as effectsize "refit": numeric vars z-scored, factors untouched)
std_beta_fast <- function(y, x, age, educ, sexm, extra = NULL) {
  z <- function(v) (v - mean(v)) / sd(v)
  X <- cbind(1, z(x), z(age), z(educ), sexm, extra)
  fit <- lm.fit(X, z(y))
  unname(fit$coefficients[2])
}
extra_matrix <- function(s, extra_cov) {
  if (is.null(extra_cov)) return(NULL)
  mm <- model.matrix(as.formula(paste("~", paste(extra_cov, collapse = "+"))), s)
  mm[, -1, drop = FALSE]
}

drop_flat_covs <- function(s, extra_cov) {
  if (is.null(extra_cov)) return(NULL)
  keep <- vapply(extra_cov, function(v) length(unique(s[[v]])) > 1, TRUE)
  if (any(!keep)) attr(s, "dropped") <- extra_cov[!keep]
  if (any(keep)) extra_cov[keep] else NULL
}
assoc_one <- function(d, test, region, extra_cov = NULL) {
  vars <- c(test, region, "age", "sex", "educ", extra_cov)
  s <- d[complete.cases(d[, vars]), vars, drop = FALSE]
  s[] <- lapply(s, function(v) if (is.factor(v)) droplevels(v) else v)
  ec0 <- extra_cov; extra_cov <- drop_flat_covs(s, extra_cov)
  out <- data.frame(test = test, region = region, n = nrow(s), beta_std = NA, ci_lo = NA, ci_hi = NA, p = NA,
                    note = if (length(setdiff(ec0, extra_cov))) paste("covariate with one level dropped:", paste(setdiff(ec0, extra_cov), collapse = ",")) else "")
  if (nrow(s) < MIN_N_MODEL) { out$note <- "n < 30: skipped"; return(out) }
  if (length(unique(s[[test]])) < 2) { out$note <- "no variance in test"; return(out) }
  f <- as.formula(paste(test, "~", region, "+", covars_formula(extra_cov)))
  fit <- eval(bquote(lm(.(f), data = s)))   # formula embedded in the call so 'refit' can re-evaluate it
  sp <- standardize_parameters(fit, method = "refit")
  row <- sp[sp$Parameter == region, ]
  out$beta_std <- row$Std_Coefficient; out$ci_lo <- row$CI_low; out$ci_hi <- row$CI_high
  out$p <- summary(fit)$coefficients[region, 4]
  fast <- std_beta_fast(s[[test]], s[[region]], s$age, s$educ, as.numeric(s$sex == "Male"), extra_matrix(s, extra_cov))
  attr(out, "fast_diff") <- abs(fast - out$beta_std)
  out
}

boot_beta_diff <- function(d, test, r1, r2, extra_cov = NULL, nboot = N_BOOT_BETA, seed = SEED) {
  vars <- c(test, r1, r2, "age", "sex", "educ", extra_cov)
  s <- d[complete.cases(d[, vars]), vars, drop = FALSE]
  s[] <- lapply(s, function(v) if (is.factor(v)) droplevels(v) else v)
  extra_cov <- drop_flat_covs(s, extra_cov)
  out <- data.frame(test = test, region_1 = r1, region_2 = r2, n = nrow(s), diff = NA, ci_lo = NA, ci_hi = NA,
                    ci90_lo = NA, ci90_hi = NA, p_boot = NA, n_boot_ok = NA, note = "")
  if (nrow(s) < MIN_N_MODEL) { out$note <- "n < 30: skipped"; return(out) }
  sexm <- as.numeric(s$sex == "Male"); E <- extra_matrix(s, extra_cov)
  est <- function(i) {
    Ei <- if (is.null(E)) NULL else E[i, , drop = FALSE]
    std_beta_fast(s[[test]][i], s[[r1]][i], s$age[i], s$educ[i], sexm[i], Ei) -
      std_beta_fast(s[[test]][i], s[[r2]][i], s$age[i], s$educ[i], sexm[i], Ei)
  }
  out$diff <- est(seq_len(nrow(s)))
  set.seed(seed)
  bs <- vapply(seq_len(nboot), function(b) tryCatch(est(sample.int(nrow(s), replace = TRUE)), error = function(e) NA_real_), 0)
  bs <- bs[is.finite(bs)]
  out$n_boot_ok <- length(bs)
  if (length(bs) >= 10) {
    q <- quantile(bs, c(.025, .975, .05, .95)); out$ci_lo <- q[1]; out$ci_hi <- q[2]; out$ci90_lo <- q[3]; out$ci90_hi <- q[4]
    out$p_boot <- min(1, 2 * min(mean(bs <= 0), mean(bs >= 0)), na.rm = TRUE)
    out$p_boot <- max(out$p_boot, 1 / length(bs))   # resolution limit of the bootstrap
  }
  out
}

run_D <- function(set_name, d, tests, extra_cov = NULL, tag = "") {
  hdr("D. Associations —", set_name, tag)
  tests <- tests[tests$col %in% names(d), ]
  one_family <- function(regions) {
    res <- do.call(rbind, lapply(seq_len(nrow(tests)), function(i) do.call(rbind, lapply(regions, function(r) {
      o <- assoc_one(d, tests$col[i], r, extra_cov); o$fast_diff <- attr(o, "fast_diff") %||% NA; o }))))
    res$p_fdr <- NA
    ok <- is.finite(res$p); res$p_fdr[ok] <- p.adjust(res$p[ok], method = "BH")
    res$test_label <- tests$label[match(res$test, tests$col)]
    res$domain <- tests$domain[match(res$test, tests$col)]
    res$region_label <- REGION_LABELS[res$region]
    res
  }
  main <- one_family(MAIN_REGIONS); main$family <- "main"
  sub  <- one_family(SUB_REGIONS);  sub$family <- "subregions"
  res <- rbind(main, sub); res$set <- set_name
  check(all(res$fast_diff < 1e-6, na.rm = TRUE), paste0(set_name, ": fast standardised beta equals effectsize::standardize_parameters"))
  res$fast_diff <- NULL
  res$n <- sup_n(res$n)
  logt(res[res$family == "main", c("test_label", "region_label", "n", "beta_std", "ci_lo", "ci_hi", "p", "p_fdr", "note")], "Main family")
  sfx <- paste0(set_name, tag)
  save_tab(res, paste0("D_associations_", sfx))
  # paired bootstrap differences
  pairs <- rbind(c("amyg", "ca1"), c("amyg", "prc"), cbind(SUB_REGIONS, "amyg"))
  grid <- expand.grid(i = seq_len(nrow(tests)), j = seq_len(nrow(pairs)))
  grid <- grid[order(grid$i, grid$j), ]
  bd <- do.call(rbind, par_lapply(seq_len(nrow(grid)), function(k)
    boot_beta_diff(d, tests$col[grid$i[k]], pairs[grid$j[k], 1], pairs[grid$j[k], 2], extra_cov)))
  bd$test_label <- tests$label[match(bd$test, tests$col)]
  bd$comparison <- paste(REGION_LABELS[bd$region_1], "-", REGION_LABELS[bd$region_2])
  bd$family <- ifelse(bd$region_1 %in% SUB_REGIONS, "subregion vs amygdala", "main")
  bd$excludes_zero <- bd$ci_lo > 0 | bd$ci_hi < 0
  bd$p_fdr <- ave(bd$p_boot, bd$family, FUN = function(p) { o <- p; k <- is.finite(p); o[k] <- p.adjust(p[k], "BH"); o })
  bd$equivalent <- bd$ci90_lo > -EQUIV_BOUND & bd$ci90_hi < EQUIV_BOUND   # TOST at alpha .05, bound = EQUIV_BOUND
  bd$set <- set_name; bd$n <- sup_n(bd$n)
  logt(bd[bd$family == "main", c("test_label", "comparison", "n", "diff", "ci_lo", "ci_hi", "p_boot", "p_fdr", "equivalent", "note")],
       paste0("Bootstrap beta differences (equivalent = 90% CI within +/-", EQUIV_BOUND, ")"))
  logt(bd[bd$family != "main", c("test_label", "comparison", "n", "diff", "ci_lo", "ci_hi", "p_fdr", "equivalent")], "Subregion vs whole amygdala")
  save_tab(bd, paste0("D_beta_differences_", sfx))
  invisible(list(assoc = res, diff = bd))
}
`%||%` <- function(a, b) if (is.null(a)) b else a

plot_fig2 <- function(res_list, family = "main") {
  res <- do.call(rbind, res_list)
  res <- res[res$family == family & is.finite(res$beta_std), ]
  res$cohort <- factor(res$cohort, unique(res$cohort))
  res$region_label <- factor(res$region_label, unique(REGION_LABELS[if (family == "main") MAIN_REGIONS else SUB_REGIONS]))
  res$sig <- factor(ifelse(res$p_fdr < 0.001, "p < 0.001", ifelse(res$p_fdr < 0.01, "p < 0.01", ifelse(res$p_fdr < 0.05, "p < 0.05", "n.s."))),
                    c("p < 0.001", "p < 0.01", "p < 0.05", "n.s."))
  lev <- unique(res$test_label[order(res$domain != "Behaviour", seq_len(nrow(res)))])
  res$test_label <- factor(res$test_label, rev(lev))
  xr <- range(c(res$ci_lo, res$ci_hi, -0.5, 0.5), na.rm = TRUE)
  one <- function(co) {
    x <- res[res$cohort == co, ]; x$test_label <- droplevels(x$test_label)
    ggplot(x, aes(beta_std, test_label, colour = sig)) +
      geom_vline(xintercept = c(-0.75, -0.25, 0.25, 0.75), linewidth = 0.25, colour = "grey93") +
      geom_vline(xintercept = c(-0.5, 0.5), linewidth = 0.3, colour = "grey80") +
      geom_vline(xintercept = 0, linewidth = 0.35, colour = "grey55") +
      geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi), height = 0, linewidth = 0.5) +
      geom_point(size = 1.6) +
      facet_wrap(~ region_label, nrow = 1) +
      scale_x_continuous(breaks = seq(-1, 1, 0.5), limits = xr) +
      scale_colour_manual(values = c("p < 0.001" = "#7B1E1E", "p < 0.01" = "#C0392B", "p < 0.05" = "#E8A090", "n.s." = "grey60"),
                          labels = function(x) paste0("FDR ", x), drop = TRUE, limits = levels(res$sig)[levels(res$sig) %in% res$sig]) +
      labs(x = "Standardised \u03b2 (95% CI)", y = NULL, colour = NULL, title = co) +
      theme_pub(9) + theme(panel.spacing.x = unit(1, "lines"), plot.title = element_text(hjust = 0))
  }
  nt <- sapply(levels(res$cohort), function(co) length(unique(res$test_label[res$cohort == co])))
  wrap_plots(lapply(levels(res$cohort), one), ncol = 1, heights = nt) + plot_layout(guides = "collect") & theme(legend.position = "top")
}

# =============================================================================
# E. MBI discrimination
# =============================================================================
fit_roc <- function(y, x) roc(response = y, predictor = x, levels = c(0, 1), direction = "<", quiet = TRUE)

run_E <- function(set_name, d, sample = c("CU", "all", "ADcontinuum", "ADcontinuum_cdr05"), tag = "", outcome = c("mbi", "cdr05")) {
  sample <- match.arg(sample); outcome <- match.arg(outcome)
  hdr("E.", if (outcome == "mbi") "MBI" else "CDR 0.5 vs 0", "discrimination —", set_name, "| sample:", sample, tag)
  s <- switch(sample, CU = d[d$dx %in% "CU", ], all = d, ADcontinuum = d[d$dx_group %in% c("CU", "CI A+"), ],
              ADcontinuum_cdr05 = d[d$dx_group %in% c("CU", "CI A+") & d$cdr_global %in% c(0, 0.5), ])
  if (outcome == "cdr05") { s <- s[s$cdr_global %in% c(0, 0.5), ]; s$mbi <- as.numeric(s$cdr_global == 0.5) }
  s <- s[!is.na(s$mbi), ]
  regs <- c(MAIN_REGIONS, SUB_REGIONS)
  s <- s[complete.cases(s[, regs]), ]
  n1 <- sum(s$mbi == 1); n0 <- sum(s$mbi == 0)
  logp("  n = ", sup_n(nrow(s)), if (outcome == "mbi") " (MBI+ " else " (CDR 0.5: ", sup_n(n1), if (outcome == "mbi") ", MBI- " else ", CDR 0: ", sup_n(n0), ")")
  if (nrow(s) < MIN_N_MODEL || n1 < SMALL_CELL || n0 < SMALL_CELL) {
    logp("  Too few participants (n < 30 or a class < 5): ROC skipped.")
    return(invisible(NULL))
  }
  rocs <- lapply(setNames(regs, regs), function(r) fit_roc(s$mbi, s[[r]]))
  auc_tab <- do.call(rbind, lapply(regs, function(r) {
    ci <- ci.auc(rocs[[r]], method = "delong")
    op <- function(x, input, ret) tryCatch(as.numeric(coords(rocs[[r]], x = x, input = input, ret = ret, transpose = FALSE)[1, 1]), error = function(e) NA)
    data.frame(region = unname(REGION_LABELS[r]), auc = as.numeric(ci[2]), ci_lo = as.numeric(ci[1]), ci_hi = as.numeric(ci[3]),
               sens_at_spec90 = op(0.9, "specificity", "sensitivity"), spec_at_sens90 = op(0.9, "sensitivity", "specificity"),
               median_pos = median(s[[r]][s$mbi == 1]), median_neg = median(s[[r]][s$mbi == 0]))
  }))
  auc_tab$n <- sup_n(nrow(s)); auc_tab$n_mbi <- sup_n(n1); auc_tab$sample <- sample; auc_tab$set <- set_name; auc_tab$outcome <- outcome
  auc_tab$family <- ifelse(auc_tab$region %in% REGION_LABELS[MAIN_REGIONS], "main", "subregions")
  logt(auc_tab, "AUC (DeLong 95% CI)")
  pairs <- rbind(c("amyg", "ca1"), c("amyg", "prc"), cbind(SUB_REGIONS, "amyg"))
  tests <- do.call(rbind, lapply(seq_len(nrow(pairs)), function(j) {
    rt <- roc.test(rocs[[pairs[j, 1]]], rocs[[pairs[j, 2]]], method = "delong", paired = TRUE)
    data.frame(comparison = paste(REGION_LABELS[pairs[j, 1]], "vs", REGION_LABELS[pairs[j, 2]]),
               auc_1 = as.numeric(auc(rocs[[pairs[j, 1]]])), auc_2 = as.numeric(auc(rocs[[pairs[j, 2]]])),
               z = unname(rt$statistic), p = rt$p.value,
               family = ifelse(pairs[j, 1] %in% SUB_REGIONS, "subregion vs amygdala", "main"))
  }))
  tests$p_fdr <- ave(tests$p, tests$family, FUN = function(p) p.adjust(p, "BH"))
  tests$sample <- sample; tests$set <- set_name
  logt(tests, "Paired DeLong tests")
  sfx <- paste0(if (outcome == "cdr05") "cdr05_" else "", set_name, "_", sample, tag)
  save_tab(auc_tab, paste0("E_auc_", sfx))
  save_tab(tests, paste0("E_delong_", sfx))
  invisible(list(rocs = rocs, auc = auc_tab, tests = tests))
}

mbi_prevalence <- function(set_name, d, cutoff, measure) {
  cu <- d[d$dx %in% "CU" & !is.na(d$mbi_score), ]
  al <- d[!is.na(d$mbi_score), ]
  data.frame(set = set_name, measure = measure, cutoff = cutoff,
             n_CU_with_score = sup_n(nrow(cu)), n_CU_at_or_above = sup_n(sum(cu$mbi_score >= cutoff)),
             pct_CU_at_or_above = if (nrow(cu)) round(100 * mean(cu$mbi_score >= cutoff), 1) else NA,
             CU_p80 = if (nrow(cu) >= SMALL_CELL) unname(quantile(cu$mbi_score, .8)) else NA,
             n_all_with_score = sup_n(nrow(al)), n_all_at_or_above = sup_n(sum(al$mbi_score >= cutoff)),
             pct_all_at_or_above = if (nrow(al)) round(100 * mean(al$mbi_score >= cutoff), 1) else NA)
}

plot_roc <- function(roc_res_list, regions = MAIN_REGIONS) {
  curves <- list(); labs_df <- list()
  for (nm in names(roc_res_list)) {
    rr <- roc_res_list[[nm]]; if (is.null(rr)) next
    lab_lines <- character()
    for (r in regions) {
      ro <- rr$rocs[[r]]
      ci <- ci.auc(ro, method = "delong")
      tab_auc <- rr$auc$auc[rr$auc$region == REGION_LABELS[r]]
      check(isTRUE(all.equal(as.numeric(ci[2]), tab_auc)), paste0("AUC label equals computed AUC: ", nm, " ", r))
      lab_lines <- c(lab_lines, sprintf("%s: %.3f [%.3f-%.3f]", REGION_LABELS[r], ci[2], ci[1], ci[3]))
      curves[[length(curves) + 1]] <- data.frame(cohort = nm, region = unname(REGION_LABELS[r]),
                                                 fpr = 1 - ro$specificities, tpr = ro$sensitivities)
    }
    labs_df[[nm]] <- data.frame(cohort = nm, label = paste(c("AUC [95% CI]", lab_lines), collapse = "\n"))
  }
  cv <- do.call(rbind, curves); lb <- do.call(rbind, labs_df)
  cv$cohort <- factor(cv$cohort, unique(cv$cohort)); lb$cohort <- factor(lb$cohort, levels(cv$cohort))
  cv$region <- factor(cv$region, REGION_LABELS[regions])
  cv <- cv[order(cv$cohort, cv$region, cv$fpr, cv$tpr), ]
  pal <- c(Amygdala = "#C0392B", Perirhinal = "#2E86C1", CA1 = "#27AE60",
           Basal = "#8E44AD", Lateral = "#E69F00", `Centro-medial` = "#16A085")
  ggplot(cv, aes(fpr, tpr, colour = region)) +
    geom_abline(linetype = "dotted", colour = "grey50") +
    geom_step(linewidth = 0.45) +
    geom_text(data = lb, aes(x = 1, y = 0.02, label = label), inherit.aes = FALSE,
              hjust = 1, vjust = 0, size = 2.7, lineheight = 0.95) +
    facet_wrap(~cohort, nrow = 1) +
    coord_equal() +
    scale_colour_manual(values = pal[REGION_LABELS[regions]]) +
    labs(x = "1 - specificity", y = "Sensitivity", colour = NULL) +
    theme_pub(9)
}

# =============================================================================
# Stage heatmaps and agreement (layout of the CA1 paper, Fig. 4)
# =============================================================================
ROMAN <- c("0", "I", "II", "III", "IV", "V", "VI")
collapse_disc <- function(st) {
  out <- ifelse(st %in% as.character(0:6), ROMAN[suppressWarnings(as.integer(st)) + 1],
         ifelse(st %in% c("DH", "DHS", "D"), "Disc", NA))
  factor(out, c(ROMAN, "Disc"))
}

# x = reference staging (columns), y = compared staging; cells = % of column
plot_stage_heatmap <- function(x_stage, y_stage, xlab, ylab, title) {
  ok <- !is.na(x_stage) & !is.na(y_stage)
  x <- collapse_disc(x_stage[ok]); y <- collapse_disc(y_stage[ok])
  tb <- as.data.frame(table(x = x, y = y)); names(tb)[3] <- "n"
  coln <- tapply(tb$n, tb$x, sum)
  tb$pct <- ifelse(coln[as.character(tb$x)] > 0, 100 * tb$n / coln[as.character(tb$x)], NA)
  small <- tb$n > 0 & tb$n < SMALL_CELL & !FIG_SHOW_SMALL_COUNTS
  tb$label <- ifelse(tb$n == 0, "", ifelse(small, "<5", sprintf("%.1f%%", tb$pct)))
  tb$fill <- ifelse(tb$n == 0, 0, ifelse(small, NA, tb$pct))
  xn <- if (FIG_SHOW_SMALL_COUNTS) as.character(coln) else sup_n(coln)
  xlabels <- paste0(levels(x), "\n(n = ", xn, ")")
  ggplot(tb, aes(x, y, fill = fill)) +
    geom_tile(colour = "white", linewidth = 0.4) +
    geom_text(aes(label = label), size = 2.6) +
    scale_fill_gradient(low = "#F4F8FB", high = "#CBBB6E", limits = c(0, 100), na.value = "grey88", name = "% by col") +
    scale_x_discrete(labels = xlabels, drop = FALSE) + scale_y_discrete(drop = FALSE) +
    labs(x = xlab, y = ylab, title = title) +
    theme_tiles(9) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
}

wkappa <- function(a, b, k = 7) {   # quadratic-weighted kappa on ordinal stages 0..6
  a <- factor(a, 0:(k - 1)); b <- factor(b, 0:(k - 1))
  O <- table(a, b) / length(a); E <- outer(rowSums(O), colSums(O))
  W <- 1 - outer(0:(k - 1), 0:(k - 1), function(i, j) (i - j)^2) / (k - 1)^2
  (sum(W * O) - sum(W * E)) / (1 - sum(W * E))
}
agreement_stats <- function(s1, s2) {
  ok <- !is.na(s1) & !is.na(s2); a <- s1[ok]; b <- s2[ok]
  c1 <- as.character(collapse_disc(a)); c2 <- as.character(collapse_disc(b))
  ord <- a %in% as.character(0:6) & b %in% as.character(0:6)
  ai <- as.integer(a[ord]); bi <- as.integer(b[ord])
  c(n = length(a), n_ordinal_both = sum(ord),
    weighted_kappa = if (sum(ord) > 10) wkappa(ai, bi) else NA,            # quadratic weights = squared stage distance
    mean_sq_stage_diff = if (sum(ord)) mean((ai - bi)^2) else NA,
    exact_agreement_pct = 100 * mean(c1 == c2),
    within_one_stage_pct = if (sum(ord)) 100 * mean(abs(ai - bi) <= 1) else NA,
    disc_pct_1 = 100 * mean(c1 == "Disc"), disc_pct_2 = 100 * mean(c2 == "Disc"))
}

# =============================================================================
# Correlations of a region with Braak II vs Braak III SUVR
# =============================================================================
# Meng, Rosenthal & Rubin (1992): two dependent correlations sharing one variable
mrr_test <- function(r1, r2, rx, n) {
  z1 <- atanh(r1); z2 <- atanh(r2); rm2 <- (r1^2 + r2^2) / 2
  f <- min(1, (1 - rx) / (2 * (1 - rm2))); h <- (1 - f * rm2) / (1 - rm2)
  Z <- (z1 - z2) * sqrt((n - 3) / (2 * (1 - rx) * h))
  c(z = Z, p = 2 * pnorm(-abs(Z)))
}
run_corr <- function(set_name, d, targets = c("amyg", SUB_REGIONS, "ca1", "prc"), nboot = N_BOOT_BETA) {
  hdr("Correlation with Braak II vs Braak III SUVR —", set_name)
  refs <- c("braak2", "braak3", "braak3_noamyg")
  grid <- expand.grid(m = c("pearson", "spearman"), t = targets, stringsAsFactors = FALSE)
  out <- par_lapply(seq_len(nrow(grid)), function(g) { t <- grid$t[g]; m <- grid$m[g]; o <- list()
    s <- d[complete.cases(d[, c(t, refs)]), c(t, refs)]
    n <- nrow(s); if (n < MIN_N_MODEL) return(o)
    if (m == "spearman") s[] <- lapply(s, rank)
    r <- cor(s)
    for (r3 in c("braak3", "braak3_noamyg")) {
      tst <- mrr_test(r[t, "braak2"], r[t, r3], r["braak2", r3], n)
      set.seed(SEED)
      bs <- replicate(nboot, { i <- sample.int(n, replace = TRUE); cc <- cor(s[i, c(t, "braak2", r3)]); cc[1, 2] - cc[1, 3] })
      o[[length(o) + 1]] <- data.frame(set = set_name, region = unname(REGION_LABELS[t]), method = m, n = n,
        r_braak2 = r[t, "braak2"], comparator = r3, r_comparator = r[t, r3], r_braak2_comparator = r["braak2", r3],
        diff = r[t, "braak2"] - r[t, r3], diff_ci_lo = quantile(bs, .025), diff_ci_hi = quantile(bs, .975),
        mrr_z = unname(tst["z"]), mrr_p = unname(tst["p"]))
    }
    o })
  out <- unlist(out, recursive = FALSE)
  if (!length(out)) { logp("  n < 30: correlations skipped."); return(invisible(NULL)) }
  res <- do.call(rbind, out); rownames(res) <- NULL
  logt(res[res$method == "spearman", c("region", "n", "r_braak2", "comparator", "r_comparator", "diff", "diff_ci_lo", "diff_ci_hi", "mrr_p")],
       "Spearman (Pearson in the CSV)")
  save_tab(res, paste0("H_braak2_vs_braak3_correlation_", set_name))
  # how separable are the subregions?
  rr <- c("amyg", SUB_REGIONS, "ca1", "prc")
  ic <- round(cor(d[, rr], use = "pairwise.complete.obs", method = "spearman"), 3)
  dimnames(ic) <- list(unname(REGION_LABELS[rr]), unname(REGION_LABELS[rr]))
  logt(cbind(region = rownames(ic), as.data.frame(ic)), "Spearman inter-region correlations")
  save_tab(cbind(region = rownames(ic), as.data.frame(ic)), paste0("H_region_intercorrelations_", set_name))
  invisible(res)
}

# ---- Memory composite (same tests for everyone; equal weight per test) ---------------------
#   Returns an n x M matrix (M = MI_M for TRIAD, 1 for ADNI); NA where fewer than MEM_MIN_TESTS tests are present.
#   A test is present when its required subscores (MEM_REQUIRED; default all) are observed; other missing subscores
#   are taken from the imputations. z of each subscore vs ref_d (reference rows, e.g. CU A-), within each imputation.
mem_present <- function(d, cohort) {
  tests <- MEM_TESTS[[cohort]]; req <- MEM_REQUIRED[[cohort]] %||% list()
  matrix(vapply(names(tests), function(t) { cc <- req[[t]] %||% tests[[t]]
    rowSums(is.na(as.data.frame(d)[, cc, drop = FALSE])) == 0 }, logical(nrow(d))), nrow = nrow(d), dimnames = list(NULL, names(tests)))
}
memory_composite <- function(d, cohort, ref_d) {
  tests <- MEM_TESTS[[cohort]]; d <- as.data.frame(d); ref_d <- as.data.frame(ref_d)
  have <- function(df, cc) cc %in% names(df)
  if (!all(vapply(unlist(tests), have, TRUE, df = d))) return(matrix(NA_real_, nrow(d), 1))
  elig <- rowSums(mem_present(d, cohort)) >= MEM_MIN_TESTS[[cohort]]
  M <- if (cohort == "TRIAD" && have(d, paste0("mi_", tests[[1]][1], "_1"))) MI_M else 1
  getv <- function(df, cc, k) { v <- as.numeric(df[[cc]]); mi <- paste0("mi_", cc, "_", k)
    if (M > 1 && have(df, mi)) { w <- is.na(v); v[w] <- df[[mi]][w] }; v }
  vapply(seq_len(M), function(k) {
    tz <- vapply(tests, function(cc) rowMeans(matrix(vapply(cc, function(c1) { r <- getv(ref_d, c1, k)
      (getv(d, c1, k) - mean(r, na.rm = TRUE)) / sd(r, na.rm = TRUE) }, numeric(nrow(d))), nrow = nrow(d))), numeric(nrow(d)))
    out <- rowMeans(matrix(tz, nrow = nrow(d))); out[!elig] <- NA; out }, numeric(nrow(d)))
}
# Rubin's rules: list of list(co = named estimates, V = covariance) -> pooled co, V (total variance), df
pool_rubin <- function(fits) {
  M <- length(fits); if (M == 1) return(c(fits[[1]], list(df = Inf)))
  Q <- matrix(sapply(fits, `[[`, "co"), nrow = length(fits[[1]]$co), dimnames = list(names(fits[[1]]$co), NULL)); Qb <- rowMeans(Q)
  U <- Reduce(`+`, lapply(fits, `[[`, "V")) / M; B <- matrix(stats::cov(t(Q)), nrow(Q), dimnames = dimnames(U))
  Tv <- U + (1 + 1 / M) * B; r <- (1 + 1 / M) * diag(B) / pmax(diag(U), 1e-12)
  list(co = Qb, V = Tv, df = (M - 1) * (1 + 1 / pmax(r, 1e-12))^2)
}

# ---- Shared vs unique variance (22_incremental_fit.R, 23_h2h_associations.R) ---------------------------
inc_parts <- function(y, C, R) {
  r2 <- function(y, X) { f <- .lm.fit(X, y); 1 - sum(f$residuals^2) / sum((y - mean(y))^2) }
  r_cov <- r2(y, C); r_all <- r2(y, cbind(C, R))
  uniq <- vapply(colnames(R), function(r) r_all - r2(y, cbind(C, R[, setdiff(colnames(R), r), drop = FALSE])), 0)
  c(r2_cov = r_cov, r2_all = r_all, tau_total = r_all - r_cov, setNames(uniq, paste0("unique_", names(uniq))),
    shared = (r_all - r_cov) - sum(uniq))
}
# d: data with outcome columns tt$col; Rsrc: data whose region columns are used (default d; head-to-head: other tracer)
# ref: optional comparator region (e.g. whole amygdala for its subregions): R2 beyond covariates of that region alone, same sample
inc_fit <- function(d, tt, RG, Rsrc = d, seed_offset = 0, nboot = N_BOOT_BETA, ref = NULL) {
  rss <- function(y, X) sum(.lm.fit(X, y)$residuals^2)
  res <- do.call(rbind, par_lapply(seq_len(nrow(tt)), function(i) {
    s <- data.frame(y = d[[tt$col[i]]], age = d$age, sex = d$sex, educ = d$educ, Rsrc[, RG, drop = FALSE])
    if (!is.null(ref)) s$.ref <- Rsrc[[ref]]
    s <- s[complete.cases(s), ]; n <- nrow(s)
    if (n < MIN_N_MODEL || length(unique(s$y)) < 2) return(NULL)
    z <- function(x) (x - mean(x)) / sd(x)
    y <- z(s$y); C <- cbind(1, z(s$age), as.numeric(s$sex == "Male"), z(s$educ))
    R <- sapply(RG, function(r) z(s[[r]])); colnames(R) <- RG
    e <- inc_parts(y, C, R)
    ref_total <- if (is.null(ref)) NA_real_ else { r2 <- function(X) 1 - sum(.lm.fit(X, y)$residuals^2) / sum((y - mean(y))^2)
                                                    r2(cbind(C, z(s$.ref))) - r2(C) }
    rf <- rss(y, cbind(C, R)); dff <- n - ncol(C) - ncol(R)
    # standardised beta of each region adjusted for the other regions (joint model); its t-test p equals the unique-R2 F-test p
    Xj <- cbind(C, R); fj <- lm.fit(Xj, y); cf <- fj$coefficients[-(1:ncol(C))]
    se <- sqrt(diag(solve(crossprod(Xj))) * rf / dff)[-(1:ncol(C))]; tq <- qt(.975, dff)
    b_single <- vapply(RG, function(r) .lm.fit(cbind(C, R[, r]), y)$coefficients[ncol(C) + 1], 0)
    pF <- vapply(RG, function(r) { rr <- rss(y, cbind(C, R[, setdiff(RG, r), drop = FALSE]))
      pf((rr - rf) / (rf / dff), 1, dff, lower.tail = FALSE) }, 0)
    set.seed(SEED + seed_offset + i)
    B <- t(replicate(nboot, { k <- sample.int(n, replace = TRUE); inc_parts(y[k], C[k, ], R[k, , drop = FALSE]) }))
    q <- function(v, p) unname(quantile(v, p, na.rm = TRUE))
    do.call(rbind, lapply(RG, function(r) {
      u <- paste0("unique_", r)
      out <- data.frame(test = tt$col[i], test_label = tt$label[i], region = r, region_label = unname(INC_LABELS[r]), n = n,
                        r2_cov = e[["r2_cov"]], r2_all = e[["r2_all"]], tau_total = e[["tau_total"]], shared = e[["shared"]],
                        unique_r2 = e[[u]], unique_lo = q(B[, u], .025), unique_hi = q(B[, u], .975),
                        pct_of_tau = 100 * e[[u]] / e[["tau_total"]], p_F = pF[[r]],
                        beta_single = unname(b_single[r]), beta_adjusted = unname(cf[match(r, RG)]),
                        beta_adj_lo = unname(cf[match(r, RG)] - tq * se[match(r, RG)]), beta_adj_hi = unname(cf[match(r, RG)] + tq * se[match(r, RG)]),
                        amyg_minus_this = NA, amd_lo = NA, amd_hi = NA, ref_total = ref_total)
      if ("amyg" %in% RG && r != "amyg") { dd <- B[, "unique_amyg"] - B[, u]
        out$amyg_minus_this <- e[["unique_amyg"]] - e[[u]]; out$amd_lo <- q(dd, .025); out$amd_hi <- q(dd, .975) }
      out }))
  }))
  if (is.null(res)) return(NULL)
  res$p_fdr <- p.adjust(res$p_F, "BH"); res
}
inc_log <- function(res) {
  show <- res; show$n <- sup_n(show$n)
  logt(show[, c("test_label", "region_label", "n", "tau_total", "shared", "unique_r2", "unique_lo", "unique_hi", "pct_of_tau", "p_fdr")],
       "Variance explained by tau beyond covariates: shared vs unique to each region (R2 units)")
  if (any(!is.na(show$amyg_minus_this)))
    logt(show[!is.na(show$amyg_minus_this), c("test_label", "region_label", "amyg_minus_this", "amd_lo", "amd_hi")],
         "Amygdala-unique minus this region's unique R2 (paired bootstrap 95% CI)")
  logt(show[, c("test_label", "region_label", "n", "beta_single", "beta_adjusted", "beta_adj_lo", "beta_adj_hi", "p_fdr")],
       "Standardised beta of each region alone and adjusted for the other regions of the set (p = unique-R2 F-test, BH-FDR)")
  sig <- res[res$p_fdr < 0.05, ]
  logp("Unique parts with FDR p < 0.05: ", if (nrow(sig)) paste0(sig$region_label, " (", sig$test_label, ")", collapse = "; ") else "none")
  logp("Unique share of tau-explained variance: median ", sprintf("%.1f%%", median(res$pct_of_tau, na.rm = TRUE)),
       " | largest ", sprintf("%.1f%%", max(res$pct_of_tau, na.rm = TRUE)))
}
inc_plot <- function(A, RG, test_order) {
  lv <- c("Shared", unname(INC_LABELS[RG]))
  fd <- do.call(rbind, lapply(split(A, list(A$cohort, A$test), drop = TRUE), function(x) {
    m <- match(RG, x$region)
    data.frame(cohort = x$cohort[1], test_label = x$test_label[1], part = lv,
               r2 = c(max(x$shared[1], 0), pmax(x$unique_r2[m], 0)), sig = c(FALSE, x$p_fdr[m] < 0.05),
               ref_total = if ("ref_total" %in% names(x)) x$ref_total[1] else NA) }))
  fd$part <- factor(fd$part, rev(lv))
  fd$test_label <- factor(fd$test_label, rev(unique(c(test_order, unique(as.character(fd$test_label))))))
  cols <- c(Shared = "grey78", setNames(unname(INC_COLS[RG]), unname(INC_LABELS[RG])))
  cohorts <- intersect(c("TRIAD", "ADNI", "MK-6240", "Flortaucipir"), unique(fd$cohort))
  one <- function(co) {
    x <- fd[fd$cohort == co, ]; x$test_label <- droplevels(x$test_label)
    x <- x[order(x$test_label, -as.integer(x$part)), ]   # left to right: shared first (last factor level)
    x$end <- ave(x$r2, x$test_label, FUN = cumsum); x$mid <- x$end - x$r2 / 2
    ggplot(x, aes(r2, test_label, fill = part)) + geom_col(width = 0.65, position = position_stack(reverse = FALSE)) +
      geom_point(data = x[x$sig & x$r2 > 0, ], aes(x = mid, y = test_label), inherit.aes = FALSE, size = 0.9, colour = "black") +
      { if (any(!is.na(x$ref_total))) geom_point(data = unique(x[!is.na(x$ref_total), c("test_label", "ref_total")]),
          aes(x = pmax(ref_total, 0), y = test_label, shape = "Amygdala alone"), inherit.aes = FALSE, size = 3, colour = "black") } +
      scale_shape_manual(values = 124, name = NULL) +
      scale_fill_manual(values = cols, breaks = lv) +
      scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
      labs(title = co, x = expression(R^2 ~ "explained by tau beyond age, sex, education"), y = NULL) + theme_pub(8) +
      theme(plot.title = element_text(hjust = 0))
  }
  nt <- sapply(cohorts, function(co) length(unique(fd$test_label[fd$cohort == co])))
  wrap_plots(lapply(cohorts, one), ncol = 1, heights = nt) + plot_layout(guides = "collect") &
    guides(fill = guide_legend(nrow = if (length(RG) > 3) 2 else 1)) & theme(legend.position = "top")
}
