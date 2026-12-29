# =============================================================================
# 21_figure_alt_staging.R — main figure: amygdala in Braak II (alternative staging) tested
#   A    reclassification at a glance: % of each cohort moved down / up (groups < 5 merged)
#   B-D  ADNI stage changers vs stable groups (memory W, CDR-SB W vs Braak 0 A-; centiloid)
#   Stage-level panels (W by stage, change by stage) are still built below but not drawn (dropped 2026-11-25).
#   Reads saved tables and staged data only (no refitting). TRIAD changer groups are n < 5 (not drawn).
# =============================================================================
source("R/00_config.R"); source("R/functions.R")
start_log("21_figure_alt_staging")
rt <- function(n) { f <- file.path(DIR_TABLES, paste0(n, ".csv")); if (file.exists(f)) as.data.frame(fread(f)) else { logp("Missing table: ", n); NULL } }
COH <- c(TRIAD_MK_main = "TRIAD", ADNI_main = "ADNI")
CCOL <- c(TRIAD = "#8C5A2E", ADNI = "#2E86C1")
th <- theme_pub(7.5)

# A-B heatmaps
hm <- lapply(names(COH), function(nm) {
  f <- derived_path("staged", nm); if (!file.exists(f)) return(NULL)
  d <- readRDS(f)
  plot_stage_heatmap(d$stage, d$stage_alt, "Standard staging", "Alternative staging (amygdala in Braak II)", COH[[nm]]) +
    theme_tiles(7.5) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 6),
          plot.title = element_text(face = "bold", size = 8), legend.key.height = unit(0.3, "cm"))
})
for (i in seq_along(hm)) if (!is.null(hm[[i]])) hm[[i]]$layers[[2]]$aes_params$size <- 2

# A reclassification summary
ordn <- function(x) suppressWarnings(as.numeric(as.character(x)))
RC <- do.call(rbind, lapply(names(COH), function(nm) {
  f <- derived_path("staged", nm); if (!file.exists(f)) return(NULL)
  d <- readRDS(f); ok <- !is.na(d$stage) & !is.na(d$stage_alt); a <- as.character(d$stage[ok]); b <- as.character(d$stage_alt[ok])
  dir <- ifelse(a == b, "unchanged", ifelse(!is.na(ordn(a)) & !is.na(ordn(b)), ifelse(ordn(b) < ordn(a), "moved down", "moved up"), "other change"))
  tb <- table(factor(dir, c("unchanged", "moved down", "moved up", "other change"))); n <- sum(tb)
  small <- if (SUPPRESS_SMALL_COUNTS) names(tb)[tb > 0 & tb < SMALL_CELL & names(tb) != "unchanged"] else character(0)
  if (length(small)) { tb["other change"] <- sum(tb[union(small, "other change")]); tb[setdiff(small, "other change")] <- 0 }
  data.frame(cohort = COH[[nm]], cat = names(tb), n = as.integer(tb), N = n, pct = 100 * as.integer(tb) / n)
}))
pA <- NULL
if (!is.null(RC)) {
  R2 <- RC[RC$cat != "unchanged" & RC$n > 0, ]
  R2$cat <- factor(R2$cat, c("other change", "moved up", "moved down"))
  un <- RC[RC$cat == "unchanged", ]; un$lab <- sprintf("%.1f%% unchanged (n = %d)", un$pct, un$N)
  R2$lab <- ifelse(SUPPRESS_SMALL_COUNTS & R2$n < SMALL_CELL, "<5", paste0(R2$n))
  xmax <- max(tapply(R2$pct, R2$cohort, sum)); un$x <- xmax * 1.04
  pA <- ggplot(R2, aes(pct, factor(cohort, c("ADNI", "TRIAD")), fill = cat)) +
    geom_col(width = 0.55, colour = "white", linewidth = 0.3) +
    geom_text(aes(label = lab), position = position_stack(vjust = 0.5), size = 2.2, colour = "white") +
    geom_text(data = un, aes(x = x, y = cohort, label = lab), inherit.aes = FALSE,
              hjust = 0, size = 2.3, colour = "grey30") +
    scale_fill_manual(values = c("moved down" = "#C0392B", "moved up" = "#2E86C1", "other change" = "grey60"),
                      labels = c("moved down" = "Moved down a stage", "moved up" = "Moved up a stage", "other change" = if (SUPPRESS_SMALL_COUNTS) "Other changes / groups < 5" else "Other changes"),
                      breaks = c("moved down", "moved up", "other change")) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.6))) +
    labs(title = "Reclassified by the alternative staging", x = "% of cohort", y = NULL) + th
}

# B-C mean W by stage, standard vs alternative overlaid
SV <- rt("N_stage_vs_reference"); pB <- NULL; pC2 <- NULL
if (!is.null(SV)) {
  SV$cohort <- factor(COH[SV$set], c("TRIAD", "ADNI")); SV$stage <- as.integer(SV$stage)
  SV <- SV[is.finite(SV$mean_W) & SV$stage <= 6, ]
  line_panel <- function(pat, ttl) {
    x <- SV[grepl(pat, SV$measure), ]; if (!nrow(x)) return(NULL)
    ggplot(x, aes(stage, mean_W, colour = staging)) +
      geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey70") +
      geom_line(position = position_dodge(width = 0.3), linewidth = 0.5) +
      geom_pointrange(aes(ymin = ci_lo, ymax = ci_hi), position = position_dodge(width = 0.3), size = 0.2, linewidth = 0.45) +
      facet_wrap(~ cohort, nrow = 1, scales = "free_y") +
      scale_x_continuous(breaks = 1:6, labels = ROMAN[2:7]) +
      scale_colour_manual(values = c(standard = "grey25", alternative = "#C0392B"),
                          labels = c(standard = "Standard (amygdala in Braak III)", alternative = "Alternative (amygdala in Braak II)"),
                          breaks = c("standard", "alternative")) +
      labs(title = ttl, x = "Braak stage", y = "W vs Braak 0 A-") + th
  }
  pB <- line_panel("^Memory", "Memory by stage"); pC2 <- line_panel("^CDR-SB", "CDR-SB by stage")
}

# D-E longitudinal panels removed 2026-12-29 (longitudinal analyses dropped from the paper)

# C precision (supplement only now)
P <- rt("Q_precision_summary"); pC <- NULL
if (!is.null(P)) {
  keep <- (P$metric == "ICC") | (P$metric == "Pearson r (log SUVR)" & P$analysis == "Cross-tracer, all pairs" & grepl("unblurred", P$set)) |
          (P$metric == "Stage changes (% of resamples)" & P$set %in% names(COH))
  P <- P[keep & (P$comparison != "Braak III without amygdala minus Braak III" | P$metric == "Stage changes (% of resamples)"), ]
  P$cohort <- ifelse(grepl("^ADNI", P$set), "ADNI", "TRIAD")
  P$metric <- factor(P$metric, c("ICC", "Pearson r (log SUVR)", "Stage changes (% of resamples)"),
                     c("Within-person ICC, CU A-\n(higher = better)", "MK-6240 vs FTP r\n(higher = better)", "Stage changes, % resamples\n(lower = better)"))
  pC <- ggplot(P, aes(estimate, cohort, colour = cohort)) + geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
    geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi), height = 0, linewidth = 0.5) + geom_point(size = 1.6) +
    facet_wrap(~ metric, ncol = 1, scales = "free_x") + scale_colour_manual(values = CCOL, guide = "none") +
    labs(title = "Precision", x = "Alternative - standard (95% CI)", y = NULL) + th
}

# D validity
W <- rt("N_stage_W_trend"); pD <- NULL
if (!is.null(W)) {
  sg <- sign(W$rho_std); W$d <- W$alt_minus_std * sg
  W$lo <- ifelse(sg > 0, W$ci_lo, -W$ci_hi); W$hi <- ifelse(sg > 0, W$ci_hi, -W$ci_lo)
  W$cohort <- COH[W$set]
  W$m <- sub(" \\(.*", "", sub(",.*", "", W$measure)); W$m[grepl("^Memory", W$measure)] <- "Memory"
  W <- W[W$m %in% c("Memory", "MBI", "CDR-SB", "MMSE", "Depression"), ]
  pD <- ggplot(W, aes(d, m, colour = cohort)) + geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
    geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.5, position = position_dodge(width = 0.5)) +
    geom_point(size = 1.6, position = position_dodge(width = 0.5)) + scale_colour_manual(values = CCOL, name = NULL) +
    labs(title = "Validity: stage vs clinical severity", x = "|\u03c1| alternative \u2212 standard (95% CI)", y = NULL) +
    th + theme(legend.position = "none")
}

# E-G ADNI changers
R <- rt("N_reclassified_vs_reference"); Am <- rt("N_amyloid_by_group"); pEG <- NULL
GL <- c("stable 1", "2 -> 1", "stable 2", "3 -> 2", "stable 3"); GLAB <- c("Stable I", "II → I", "Stable II", "III → II", "Stable III")
GFILL <- c("Stable I" = "#8C5A2E", "II → I" = "#C0392B", "Stable II" = "#A68A3E", "III → II" = "#C0392B", "Stable III" = "#6F7F5C")   # stable: dark tones; movers: red
if (!is.null(R) && !is.null(Am)) {
  mk <- function(df, y, lo, hi, title, ylab) {
    df <- df[df$set == "ADNI_main" & df$group %in% GL & is.finite(df[[y]]), ]
    if (!nrow(df)) return(NULL)
    df$g <- factor(GLAB[match(df$group, GL)], GLAB)
    ggplot(df, aes(g, .data[[y]], colour = g)) + geom_hline(yintercept = 0, linetype = 2, colour = "grey60") +
      geom_errorbar(aes(ymin = .data[[lo]], ymax = .data[[hi]]), width = 0.15, linewidth = 0.5) + geom_point(size = 2) +
      geom_text(aes(y = .data[[hi]], label = paste0("n=", n)), vjust = -0.6, size = 2, colour = "grey30") +
      scale_colour_manual(values = GFILL, guide = "none") + scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
      labs(title = title, x = NULL, y = ylab) + th + theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "none")
  }
  # 2026-11-25: distributions (boxplot + points) when participant-level values exist (derived/transition_points_ADNI_main.rds, from 15)
  ptf <- file.path(DIR_DERIVED, "transition_points_ADNI_main.rds")
  mkbox <- function(v, title, ylab, ref0 = TRUE) {
    x <- readRDS(ptf); x <- x[x$group %in% GL & is.finite(x[[v]]), ]
    nn <- table(factor(x$group, GL)); keep <- names(nn)[nn >= SMALL_CELL]; x <- x[x$group %in% keep, ]
    if (!nrow(x)) return(NULL)
    x$g <- factor(GLAB[match(x$group, GL)], GLAB[GL %in% keep])
    xl <- setNames(paste0(sub("^Stable ", "Stable\n", sub(" \u2192 ", "\u2192", levels(x$g))), "\n(n=",
                          as.integer(nn[GL[match(levels(x$g), GLAB)]]), ")"), levels(x$g))
    if (any(!grepl("^Stable", levels(x$g)))) xl[!grepl("^Stable", names(xl))] <- sub("\n", "\n\n", xl[!grepl("^Stable", names(xl))])
    ggplot(x, aes(g, .data[[v]], fill = g)) +
      { if (ref0) geom_hline(yintercept = 0, linetype = 2, colour = "grey60") } +
      geom_boxplot(outlier.shape = NA, width = 0.6, linewidth = 0.35, colour = "grey15", alpha = 0.85) +
      geom_jitter(width = 0.15, height = 0, size = 0.35, alpha = 0.6, colour = "black") +
      scale_fill_manual(values = GFILL, guide = "none") + scale_x_discrete(labels = xl) +
      labs(title = title, x = NULL, y = ylab) + th +
      theme(axis.text.x = element_text(size = 5.6, colour = "black", lineheight = 0.9), axis.text.y = element_text(size = 6.5),
            axis.title.y = element_text(size = 7.5), plot.title = element_text(size = 8.5), legend.position = "none")
  }
  memlab <- unique(R$measure[grepl("^Memory", R$measure)])
  pE <- mk(R[R$measure %in% memlab, ], "mean_W", "ci_lo", "ci_hi", "ADNI: memory", "W vs Braak 0 A-")
  pF <- mk(R[R$measure == "CDR-SB", ], "mean_W", "ci_lo", "ci_hi", "ADNI: CDR-SB", "W vs Braak 0 A-")
  pG <- mk(Am, "cl_median", "cl_lo", "cl_hi", "ADNI: amyloid", "Median centiloid")
  if (file.exists(ptf)) {
    pE <- mkbox("W_memory", "ADNI: memory", "RAVLT composite, W-score\n(vs Braak 0 A-; lower = worse)")
    pF <- mkbox("W_cdrsb", "ADNI: clinical severity", "CDR-SB, W-score\n(vs Braak 0 A-; higher = worse)")
    pG <- mkbox("cl", "ADNI: amyloid", "Centiloid", ref0 = FALSE)
  }
  pEG <- Filter(Negate(is.null), list(pE, pF, pG))
}

if (!is.null(pA) && !is.null(pB) && !is.null(pC2) && length(pEG) == 3) {
  rowBC <- (pB | pC2) + plot_layout(guides = "collect") & theme(legend.position = "top", legend.justification = "center")
  # 2026-11-25: stage-level panels (W by stage, change by stage) dropped from the main figure; the figure focuses on the
  # participants who change stage. Stage-level numbers stay in N_stage_W_trend / O_clinical_slope_contrasts.
  fig <- pA / (pEG[[1]] | pEG[[2]] | pEG[[3]]) + plot_layout(heights = c(0.55, 1)) + plot_annotation(tag_levels = "A") &
    theme(plot.tag = element_text(face = "bold", size = 10))
  save_fig(fig, "Figure_alternative_staging", 6.5, 5.2,
           legend = paste("(A) Participants whose stage changes when the amygdala moves from Braak III to Braak II: red = moved down, blue = moved up,",
                          "grey = other changes (to or from a discordant pattern). (B-D) ADNI participants who change stage (red) next to the",
                          "stable groups of their origin and destination stages: memory and CDR-SB W-scores vs Braak 0 A- (adjusted for age, sex,",
                          "education) and centiloid. Boxes: median and IQR; points: participants. Group means with bootstrap CIs are in",
                          "N_reclassified_vs_reference / N_amyloid_by_group. TRIAD stage-changer groups have n < 5 and are not shown."))
} else logp("Some panels are missing: figure not assembled.")
end_log()
