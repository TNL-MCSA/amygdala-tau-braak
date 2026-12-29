# =============================================================================
# 15_staging_clinical_contrast.R — does moving the amygdala into Braak II (alternative staging)
#   sharpen the clinical contrast between Braak II and III?
#   Measures (higher = worse for all except memory and MMSE/MoCA):
#     memory composite (mean z of the cohort's memory tests vs CU A-, >= 2 tests), MBI score,
#     neuropsychiatric scores, depression, CDR-SB (function), MMSE.
#   (1) Clinical profile by stage, standard vs alternative staging
#   (2) Every stage vs ONE reference: Braak 0 under both stagings AND amyloid-negative (CL < 24).
#       W-scores: measure adjusted for age, sex and education with the reference model, in reference-SD units.
#       Mean W per stage under each staging; alternative minus standard per stage (paired participant bootstrap,
#       reference refitted in each resample; 90% CI for equivalence within +/- EQUIV_BOUND); stage-W trend (Spearman).
#   (3) Participants who change stage: profiles, and W-scores / amyloid vs the same reference
#       (no pairwise comparisons between stages or groups)
#   (4) Within Braak I-II (standard): amygdala-positive vs amygdala-negative
# =============================================================================
source("R/00_config.R"); source("R/functions.R")
start_log("15_staging_clinical_contrast")
tests <- readRDS(file.path(DIR_DERIVED, "tests.rds"))

add_measures <- function(d, cohort) {
  tt <- tests[[cohort]]
  ref <- d$dx_group %in% "CU" & d$cl24 %in% 0
  MC <<- memory_composite(d, cohort, d[ref, ])            # n x M (imputations); point value = mean across imputations
  d$memory_z <- rowMeans(MC)
  if (cohort == "TRIAD") {
    d$mbi_meas <- d$mbic_total_score; d$npi_meas <- d$npiq_severity_totalscore; d$dep_meas <- d$gds_score
  } else {
    d$mbi_meas <- d[[ADNI_BEHAV_MEASURE]]; d$npi_meas <- NA; d$dep_meas <- d$gds_GDTOTAL
  }
  d
}
MEAS <- c(memory_z = "Memory (TRIAD: LM/FCSRT/RAVLT composite; ADNI: RAVLT composite), z vs CU A-", mbi_meas = "MBI (MBI-C / NPI)", npi_meas = "NPI-Q severity (TRIAD)",
          dep_meas = "Depression (GDS)", cdrsb = "CDR-SB", mmse = "MMSE", cl = "Centiloid")

ALL_PROF <- list(); ALL_CON <- list(); ALL_RECL <- list(); ALL_AMY <- list(); ALL_MOVE <- list(); ALL_MOVEW <- list(); ALL_DIF <- list(); ALL_TRD <- list(); BOX <- list(); MC <- NULL; FIG <- list()
for (nm in c("TRIAD_MK_main", "ADNI_main")) {
  d <- readRDS(derived_path("staged", nm)); cohort <- attr(d, "meta")$cohort
  d <- add_measures(d, cohort)
  meas <- names(MEAS)[sapply(names(MEAS), function(m) sum(!is.na(d[[m]])) >= MIN_N_MODEL)]
  tl <- MEM_TESTS[[cohort]]
  okt <- sapply(tl, function(cc) rowSums(is.na(as.data.frame(d)[, cc, drop = FALSE])) == 0); okt <- matrix(okt, nrow = nrow(d))
  logp("Memory measure: ", MEM_LABEL[[cohort]], " = mean of test z-scores (", paste(names(tl), collapse = ", "),
       "; subscores averaged within test; z vs CU A-). Imputations: ", ncol(MC),
       "\n  complete tests: all = ", sup_n(sum(rowSums(okt) == length(tl))),
       if (length(tl) > 1) paste0(" | ", length(tl) - 1, " (one imputed) = ", sup_n(sum(rowSums(okt) == length(tl) - 1))) else "",
       " | excluded = ", sup_n(sum(rowSums(okt) < MEM_MIN_TESTS[[cohort]])))
  hdr(nm, "| measures:", paste(meas, collapse = ", "))
  # (1) profile by stage
  prof <- do.call(rbind, lapply(c("stage", "stage_alt"), function(sv) do.call(rbind, lapply(meas, function(m) do.call(rbind, lapply(as.character(0:6), function(st) {
    v <- d[[m]][d[[sv]] %in% st & !is.na(d[[m]])]; n <- length(v)
    data.frame(set = nm, staging = ifelse(sv == "stage", "standard", "alternative"), measure = MEAS[m], stage = st, n = sup_n(n),
               mean = if (n >= SMALL_CELL) mean(v) else NA, sd = if (n >= SMALL_CELL) sd(v) else NA,
               lo = if (n >= SMALL_CELL) mean(v) - qt(.975, n - 1) * sd(v) / sqrt(n) else NA,
               hi = if (n >= SMALL_CELL) mean(v) + qt(.975, n - 1) * sd(v) / sqrt(n) else NA)
  }))))))
  prof$pct_MBI_pos <- NA
  ALL_PROF[[nm]] <- prof; FIG[[nm]] <- prof
  # (2) every stage vs the Braak 0 A- reference
  tr <- ifelse(is.na(d$stage) | is.na(d$stage_alt), NA,
        ifelse(d$stage == d$stage_alt, paste0("stable ", d$stage), paste0(d$stage, " -> ", d$stage_alt)))
  is_ref <- d$stage %in% "0" & d$stage_alt %in% "0" & d$cl24 %in% 0
  logp("Reference (Braak 0 under both stagings, CL < 24): n = ", sup_n(sum(is_ref)))
  GR <- c(setNames(lapply(as.character(1:6), function(k) d$stage %in% k), paste0("standard|", 1:6)),
          setNames(lapply(as.character(1:6), function(k) d$stage_alt %in% k), paste0("alternative|", 1:6)))
  tg <- sort(unique(tr[!is.na(tr) & (tr %in% paste("stable", 1:3) | grepl("^[1-3] -> [1-3]$", tr))]))
  GT <- setNames(lapply(tg, function(g) tr %in% g), paste0("transition|", tg))
  GALL <- c(GR, GT)
  ordS <- suppressWarnings(as.numeric(d$stage)); ordA <- suppressWarnings(as.numeric(d$stage_alt))
  Wmeas <- setdiff(meas, "cl")                    # centiloid: reference is amyloid-negative by definition -> descriptives only
  ref_one <- function(m) {
    Mk <- if (m == "memory_z") ncol(MC) else 1
    yk <- function(k) if (m == "memory_z") MC[, k] else d[[m]]
    X <- data.frame(y = yk(1), age = d$age, male = as.numeric(d$sex == "Male"), educ = d$educ)
    ok <- complete.cases(X); n_ref <- sum(ok & is_ref)
    if (n_ref < 20) return(NULL)
    est <- function(idx, k = 1) {
      X$y <- yk(k)
      idx <- idx[ok[idx]]; r <- idx[is_ref[idx]]
      if (length(unique(r)) < 10) stop("reference too small in this resample")
      f <- lm(y ~ age + male + educ, data = X[r, ]); sg <- summary(f)$sigma
      W <- rep(NA_real_, nrow(X)); W[idx] <- (X$y[idx] - predict(f, X[idx, ])) / sg
      w <- W[idx]
      c(vapply(GALL, function(g) { v <- w[g[idx]]; if (sum(!is.na(v)) >= SMALL_CELL) mean(v, na.rm = TRUE) else NA_real_ }, 0),
        rho_std = suppressWarnings(cor(ordS[idx], w, method = "spearman", use = "pair")),
        rho_alt = suppressWarnings(cor(ordA[idx], w, method = "spearman", use = "pair")))
    }
    e <- rowMeans(vapply(seq_len(Mk), function(k) est(seq_len(nrow(d)), k), numeric(length(GALL) + 2)))
    names(e) <- names(est(seq_len(nrow(d)), 1))
    set.seed(SEED)                       # multiple imputation x bootstrap: resample b uses imputation ((b - 1) mod M) + 1 (stacked)
    B <- t(vapply(seq_len(N_BOOT_BETA), function(b) tryCatch(est(sample.int(nrow(d), replace = TRUE), ((b - 1) %% Mk) + 1),
                                                           error = function(err) rep(NA_real_, length(e))), e))
    nn <- vapply(GALL, function(g) sum(g & ok), 0L)
    list(m = m, e = e, B = B, nn = nn, n_ref = n_ref)
  }
  RR <- Filter(Negate(is.null), par_lapply(Wmeas, ref_one))
  # participant-level W (full-sample reference fit, averaged over imputations) for Figure 4 boxplots: derived/ only, never written to output
  w_pt <- function(m) {
    if (!m %in% Wmeas) return(rep(NA_real_, nrow(d)))
    Mk <- if (m == "memory_z") ncol(MC) else 1
    rowMeans(sapply(seq_len(Mk), function(k) {
      X <- data.frame(y = if (m == "memory_z") MC[, k] else d[[m]], age = d$age, male = as.numeric(d$sex == "Male"), educ = d$educ)
      ok <- complete.cases(X); r <- which(ok & is_ref); if (length(r) < 20) return(rep(NA_real_, nrow(d)))
      f <- lm(y ~ age + male + educ, data = X[r, ]); W <- rep(NA_real_, nrow(d)); W[ok] <- (X$y[ok] - predict(f, X[ok, ])) / summary(f)$sigma; W }))
  }
  saveRDS(data.frame(group = tr, W_memory = w_pt("memory_z"), W_cdrsb = w_pt("cdrsb"), cl = d$cl)[!is.na(tr) & tr %in% tg, ],
          file.path(DIR_DERIVED, paste0("transition_points_", nm, if (MEM_VARIANT == "A7") "_memA7", ".rds")))
  # participant-level values for the boxplot figure only (never written to disk)
  sn <- suppressWarnings(as.numeric(d$stage)); sa <- suppressWarnings(as.numeric(d$stage_alt))
  mv <- ifelse(d$stage %in% d$stage_alt & as.character(d$stage) == as.character(d$stage_alt), "Unchanged",
        ifelse(!is.na(sn) & !is.na(sa) & sa < sn, "Lower stage", ifelse(!is.na(sn) & !is.na(sa) & sa > sn, "Higher stage", "Discordant")))
  mv[is.na(d$stage) | is.na(d$stage_alt)] <- NA
  for (m in intersect(BOX_MEASURES, meas)) for (sv in c("stage", "stage_alt")) {
    st <- d[[sv]]
    r0 <- if (m == "cl") st %in% "0" else is_ref          # clinical: Braak 0 A- reference; centiloid: Braak 0
    g <- ifelse(r0, "Braak 0", ifelse(st %in% "1", "Braak I", ifelse(st %in% "2", "Braak II", ifelse(st %in% "3", "Braak III",
         ifelse(st %in% c("4", "5", "6"), "Braak IV-VI", NA)))))
    BOX[[length(BOX) + 1]] <- data.frame(cohort = nm, measure = m, staging = ifelse(sv == "stage", "Standard", "Alternative"),
                                         group = g, y = d[[m]], age = d$age, male = as.numeric(d$sex == "Male"), educ = d$educ,
                                         move = mv)[!is.na(g) & is.finite(d[[m]]), ]
  }
  qq <- function(v, p) unname(quantile(v, p, na.rm = TRUE))
  byst <- do.call(rbind, lapply(RR, function(r) do.call(rbind, lapply(names(GR), function(g) {
    sp <- strsplit(g, "\\|")[[1]]; n <- r$nn[[g]]
    data.frame(set = nm, measure = unname(MEAS[r$m]), staging = sp[1], stage = sp[2], n_reference = sup_n(r$n_ref), n = sup_n(n),
               mean_W = if (n >= SMALL_CELL) r$e[[g]] else NA, ci_lo = if (n >= SMALL_CELL) qq(r$B[, g], .025) else NA,
               ci_hi = if (n >= SMALL_CELL) qq(r$B[, g], .975) else NA) }))))
  logt(byst[byst$stage %in% c("1", "2", "3"), ], "Mean W-score vs Braak 0 A- (adjusted for age, sex, education; memory/MMSE: negative = worse)")
  ALL_CON[[nm]] <- byst
  dif <- do.call(rbind, lapply(RR, function(r) do.call(rbind, lapply(1:6, function(k) {
    gs <- paste0("standard|", k); ga <- paste0("alternative|", k)
    if (r$nn[[gs]] < SMALL_CELL || r$nn[[ga]] < SMALL_CELL) return(NULL)
    dd <- r$B[, ga] - r$B[, gs]
    data.frame(set = nm, measure = unname(MEAS[r$m]), stage = as.character(k), n_std = sup_n(r$nn[[gs]]), n_alt = sup_n(r$nn[[ga]]),
               W_std = r$e[[gs]], W_alt = r$e[[ga]], alt_minus_std = r$e[[ga]] - r$e[[gs]],
               ci_lo = qq(dd, .025), ci_hi = qq(dd, .975), ci90_lo = qq(dd, .05), ci90_hi = qq(dd, .95),
               equivalent = qq(dd, .05) > -EQUIV_BOUND & qq(dd, .95) < EQUIV_BOUND) }))))
  if (!is.null(dif)) { logt(dif[dif$stage %in% c("1", "2", "3"), ], "Same stage, alternative minus standard (W-score units; paired bootstrap)")
                       ALL_DIF[[nm]] <- dif }
  trd <- do.call(rbind, lapply(RR, function(r) { dd <- r$B[, "rho_alt"] - r$B[, "rho_std"]
    data.frame(set = nm, measure = unname(MEAS[r$m]), rho_std = r$e[["rho_std"]], rho_alt = r$e[["rho_alt"]],
               alt_minus_std = r$e[["rho_alt"]] - r$e[["rho_std"]], ci_lo = qq(dd, .025), ci_hi = qq(dd, .975)) }))
  logt(trd, "Spearman rho, ordinal Braak stage (0-VI) vs W-score: alternative minus standard"); ALL_TRD[[nm]] <- trd
  # transitions vs reference (W) + amyloid descriptives with the reference row
  trw <- do.call(rbind, lapply(RR, function(r) do.call(rbind, lapply(names(GT), function(g) { n <- r$nn[[g]]
    data.frame(set = nm, measure = unname(MEAS[r$m]), group = sub("^transition\\|", "", g), n = sup_n(n),
               mean_W = if (n >= SMALL_CELL) r$e[[g]] else NA, ci_lo = if (n >= SMALL_CELL) qq(r$B[, g], .025) else NA,
               ci_hi = if (n >= SMALL_CELL) qq(r$B[, g], .975) else NA) }))))
  amy_desc <- function(lab, k) {
    v <- d$cl[k]; v <- v[is.finite(v)]; a <- d$cl24[k]; a <- a[!is.na(a)]; n <- length(v)
    if (n < SMALL_CELL) return(data.frame(set = nm, group = lab, n = sup_n(n), cl_median = NA, cl_lo = NA, cl_hi = NA, pct_Apos = NA, apos_lo = NA, apos_hi = NA))
    set.seed(SEED); bm <- replicate(N_BOOT_BETA, median(sample(v, replace = TRUE))); wl <- wilson(sum(a == 1), length(a))
    data.frame(set = nm, group = lab, n = sup_n(n), cl_median = median(v), cl_lo = qq(bm, .025), cl_hi = qq(bm, .975),
               pct_Apos = 100 * mean(a == 1), apos_lo = 100 * wl[1], apos_hi = 100 * wl[2])
  }
  amt <- rbind(amy_desc("reference: Braak 0, A-", is_ref), amy_desc("Braak 0, A+ (both stagings)", d$stage %in% "0" & d$stage_alt %in% "0" & d$cl24 %in% 1),
               do.call(rbind, lapply(tg, function(g) amy_desc(g, tr %in% g))))
  if (!is.null(trw)) { logt(trw, "Stage changers and stable groups: mean W-score vs Braak 0 A-"); ALL_MOVEW[[nm]] <- trw }
  logt(amt, "Amyloid by group (median centiloid with bootstrap CI; % A+ with Wilson CI)"); ALL_MOVE[[nm]] <- amt
  # (3) reclassified participants
  keep <- tr %in% c("stable 1", "stable 2", "stable 3") | (!is.na(tr) & !grepl("^stable", tr))
  recl <- do.call(rbind, lapply(sort(unique(tr[keep])), function(g) {
    x <- d[tr %in% g, ]; n <- nrow(x)
    if (n < SMALL_CELL) return(data.frame(set = nm, transition = g, n = sup_n(n), pct_CU = NA, pct_CI_Apos = NA, pct_CI_Aneg = NA,
                                          memory_z_median = NA, pct_MBI_pos = NA, centiloid_median = NA, pct_Apos = NA,
                                          cdrsb_median = NA, mmse_median = NA, amyg_z_median = NA))
    med <- function(v) { v <- v[is.finite(v)]; if (length(v) >= SMALL_CELL) round(median(v), 2) else NA }
    pct <- function(k, den) if (den >= SMALL_CELL) round(100 * k / den, 1) else NA
    data.frame(set = nm, transition = g, n = sup_n(n), pct_CU = pct(sum(x$dx_group == "CU"), n),
               pct_CI_Apos = pct(sum(x$dx_group == "CI A+"), n), pct_CI_Aneg = pct(sum(x$dx_group == "CI A-"), n),
               memory_z_median = med(x$memory_z), pct_MBI_pos = pct(sum(x$mbi == 1, na.rm = TRUE), sum(!is.na(x$mbi))),
               centiloid_median = med(x$cl), pct_Apos = pct(sum(x$cl24 == 1, na.rm = TRUE), sum(!is.na(x$cl24))),
               cdrsb_median = med(x$cdrsb), mmse_median = med(x$mmse), amyg_z_median = NA)
  }))
  logt(recl, "Participants by standard -> alternative stage (groups with n < 5: counts only)")
  ALL_RECL[[nm]] <- recl
  # (4) regional positivity within Braak I-II (standard): amygdala, CA1, perirhinal;
  #     adjusted for stage (+ age, sex, education), then additionally for continuous hippocampal (Braak II) SUVR
  thr <- readRDS(derived_path("thresholds", nm))
  amy <- do.call(rbind, lapply(c("amyg", "ca1", "prc"), function(r) {
    d$rpos <- as.numeric(d[[r]] > thr$threshold[thr$roi == r])
    do.call(rbind, lapply(c("stage", "stage + Braak II SUVR"), function(adj) do.call(rbind, lapply(meas, function(m) {
      rows <- which(d$stage %in% c("1", "2") & complete.cases(as.data.frame(d)[, c(m, "rpos", "age", "sex", "educ", "braak2")]))
      s <- as.data.frame(d)[rows, ]
      n1 <- sum(s$rpos == 1); n0 <- sum(s$rpos == 0)
      o <- data.frame(set = nm, region = unname(REGION_LABELS[r]), adjustment = adj, measure = MEAS[m], n_pos = sup_n(n1), n_neg = sup_n(n0),
                      effect = NA, ci_lo = NA, ci_hi = NA, p = NA, note = "")
      if (n1 < SMALL_CELL || n0 < SMALL_CELL) { o$note <- "group n < 5"; return(o) }
      fml <- if (adj == "stage") scale(y) ~ rpos + stage + age + sex + educ else scale(y) ~ rpos + stage + braak2 + age + sex + educ
      fits <- lapply(seq_len(if (m == "memory_z") ncol(MC) else 1), function(k) {
        s$y <- if (m == "memory_z") MC[rows, k] else s[[m]]
        f <- tryCatch(lm(fml, data = s), error = function(e) NULL)
        if (is.null(f) || !"rpos" %in% names(coef(f))) return(NULL)
        list(co = coef(f)["rpos"], V = vcov(f)["rpos", "rpos", drop = FALSE], dfr = f$df.residual) })
      if (any(vapply(fits, is.null, TRUE))) { o$note <- "not estimable"; return(o) }
      pr <- pool_rubin(lapply(fits, function(f) f[c("co", "V")])); dfp <- min(pr$df, fits[[1]]$dfr)
      se <- sqrt(pr$V[1, 1]); o$effect <- unname(pr$co); o$ci_lo <- o$effect - qt(.975, dfp) * se; o$ci_hi <- o$effect + qt(.975, dfp) * se
      o$p <- 2 * pt(-abs(o$effect / se), dfp); o }))))
  }))
  logt(amy[, c("region", "adjustment", "measure", "n_pos", "n_neg", "effect", "ci_lo", "ci_hi", "p", "note")],
       "Within Braak I-II (standard): region-positive vs negative (standardised), adjusted for stage, age, sex, education [+ Braak II SUVR]")
  ALL_AMY[[nm]] <- amy
}
save_tab(do.call(rbind, ALL_PROF), "N_clinical_by_stage")
save_tab(do.call(rbind, ALL_CON), "N_stage_vs_reference")
if (length(ALL_DIF)) save_tab(do.call(rbind, ALL_DIF), "N_stage_vs_reference_alt_minus_std")
if (length(ALL_TRD)) save_tab(do.call(rbind, ALL_TRD), "N_stage_W_trend")
if (length(ALL_MOVEW)) save_tab(do.call(rbind, ALL_MOVEW), "N_reclassified_vs_reference")
save_tab(do.call(rbind, ALL_RECL), "N_reclassified_profiles")
if (length(ALL_MOVE)) save_tab(do.call(rbind, ALL_MOVE), "N_amyloid_by_group")
save_tab(do.call(rbind, ALL_AMY), "N_amygdala_positivity_within_BraakI_II")

pf <- do.call(rbind, ALL_CON)
pf <- pf[pf$measure %in% MEAS[c("memory_z", "mbi_meas", "cdrsb")] & is.finite(pf$mean_W), ]
pf$stage <- as.integer(pf$stage); pf$cohort <- sub("_.*", "", pf$set)
p <- ggplot(pf, aes(stage, mean_W, colour = staging)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_pointrange(aes(ymin = ci_lo, ymax = ci_hi), position = position_dodge(width = 0.4), size = 0.25) +
  geom_line(position = position_dodge(width = 0.4)) +
  facet_wrap(~ measure + cohort, ncol = 2, scales = "free") +
  scale_x_continuous(breaks = 1:6, labels = ROMAN[2:7]) +
  scale_colour_manual(values = c(standard = "grey30", alternative = "#C0392B")) +
  labs(x = "Braak stage", y = "Mean W-score vs Braak 0 A- (95% CI)", colour = "Staging") +
  theme_pub(9) + theme(legend.position = "top")
save_fig(p, "FigureS_clinical_by_stage_standard_vs_alternative", 6.5, 7)
# ---- boxplots by baseline stage (previous-paper layout) ---------------------------------
#   One figure per cohort: rows = measures, columns = standard | alternative staging.
#   Brackets: each stage vs Braak 0 (clinical: Braak 0 A-, adjusted for age, sex, education (lm);
#   centiloid: Braak 0, Wilcoxon). BH-FDR within panel. Stages with n < 5 are not drawn.
if (length(BOX)) {
  bx <- do.call(rbind, BOX)
  GL <- c("Braak 0", "Braak I", "Braak II", "Braak III", "Braak IV-VI")
  PAL <- c(`Braak 0` = "#8C5A2E", `Braak I` = "#B98A5A", `Braak II` = "#DCC394", `Braak III` = "#F6E7B8", `Braak IV-VI` = "#B7C4B3")
  sig <- function(p) ifelse(is.na(p), "", ifelse(p < .001, "***", ifelse(p < .01, "**", ifelse(p < .05, "*", "n.s."))))
  panel <- function(x, m, stg, coh, pts = FIG_SHOW_POINTS) {
    x <- x[x$measure == m & x$staging == stg, ]
    n <- table(factor(x$group, GL)); keep <- names(n)[n >= SMALL_CELL]
    x <- x[x$group %in% keep, ]; x$group <- factor(x$group, GL[GL %in% keep])
    if (!"Braak 0" %in% keep || nlevels(x$group) < 2) return(NULL)
    tests <- setdiff(levels(x$group), "Braak 0")
    pv <- sapply(tests, function(g) { s <- x[x$group %in% c("Braak 0", g), ]; s$k <- as.numeric(s$group == g)
      if (m == "cl") suppressWarnings(wilcox.test(y ~ k, data = s)$p.value)
      else { s <- s[complete.cases(s[, c("y", "age", "male", "educ")]), ]
             tryCatch(summary(lm(y ~ k + age + male + educ, data = s))$coefficients["k", 4], error = function(e) NA) } })
    pv <- p.adjust(pv, "BH")
    rng <- range(x$y); top <- rng[2]; step <- 0.10 * diff(rng)
    br <- data.frame(x1 = 1, x2 = match(tests, levels(x$group)), lab = sig(pv))
    br$yy <- top + step * seq_len(nrow(br))
    xl <- setNames(paste0(levels(x$group), "\n(n=", as.integer(n[levels(x$group)]), ")"), levels(x$group))
    lab0 <- if (m == "cl") "Braak 0" else "Braak 0 A-"; xl[1] <- sub("^Braak 0", lab0, xl[1])
    p <- ggplot(x, aes(group, y, fill = group)) +
      geom_boxplot(outlier.shape = NA, width = 0.65, linewidth = 0.35, colour = "grey15")
    if (pts) p <- p + geom_jitter(width = 0.18, height = 0, size = 0.25, alpha = 0.6, colour = "black")
    p + geom_segment(data = br, aes(x = x1, xend = x2, y = yy, yend = yy), inherit.aes = FALSE, linewidth = 0.3) +
      geom_segment(data = br, aes(x = x1, xend = x1, y = yy, yend = yy - step * 0.3), inherit.aes = FALSE, linewidth = 0.3) +
      geom_segment(data = br, aes(x = x2, xend = x2, y = yy, yend = yy - step * 0.3), inherit.aes = FALSE, linewidth = 0.3) +
      geom_text(data = br, aes(x = (x1 + x2) / 2, y = yy + step * 0.04, label = lab), inherit.aes = FALSE,
                size = ifelse(br$lab == "n.s.", 2.1, 2.8), vjust = 0) +
      scale_fill_manual(values = PAL, guide = "none") + scale_x_discrete(labels = xl) +
      scale_y_continuous(expand = expansion(mult = c(0.03, 0.06))) +
      labs(title = paste0(if (m == "memory_z") sub(" \\(.*", "", MEM_LABEL[[sub("_.*", "", coh)]]) else BOX_LABELS[[m]]$title, " \u2014 ", stg), x = "Baseline Braak stage", y = if (m == "mbi_meas") (if (grepl("^TRIAD", coh)) "MBI-C total" else "NPI total") else if (m == "memory_z") MEM_LABEL[[sub("_.*", "", coh)]] else BOX_LABELS[[m]]$y) +
      theme_pub(7.5) +
      theme(
            axis.text.x = element_text(colour = "black", size = 6.3), axis.text.y = element_text(colour = "black"))
  }
  # 2026-11-25: one figure, both cohorts (columns), standard staging only; points coloured by what the alternative
  # staging (amygdala in Braak II) does to that participant.
  MVLAB <- c(Unchanged = "Same stage", `Lower stage` = "Moves to a lower stage", `Higher stage` = "Moves to a higher stage",
             Discordant = "Moves to or from a discordant pattern")
  MVCOL <- c(Unchanged = "grey40", `Lower stage` = "#C0392B", `Higher stage` = "#2E86C1", Discordant = "#8E44AD")
  coh_order <- intersect(c("TRIAD_MK_main", "ADNI_main"), unique(bx$cohort))
  COHL <- c(TRIAD_MK_main = "TRIAD [\u00b9\u2078F]MK-6240", ADNI_main = "ADNI [\u00b9\u2078F]flortaucipir")
  pl <- list(); k <- 0
  for (m in BOX_MEASURES) for (nm in coh_order) {
    x <- bx[bx$cohort == nm & bx$measure == m, ]
    pp <- if (nrow(x)) panel(bx[bx$cohort == nm, ], m, "Standard", nm, pts = FALSE) else NULL
    if (is.null(pp)) { pl[[length(pl) + 1]] <- plot_spacer(); next }
    xs <- pp$data; xs$move <- factor(xs$move, names(MVCOL)); xs <- xs[!is.na(xs$move), ]
    xs <- xs[order(xs$move == "Unchanged", decreasing = TRUE), ]           # movers drawn on top
    k <- k + 1
    pp <- pp + geom_jitter(data = xs, aes(group, y, colour = move, size = move), inherit.aes = FALSE, width = 0.18, height = 0, alpha = 0.8) +
      scale_colour_manual(values = MVCOL, labels = MVLAB, drop = FALSE, name = "Under the alternative staging (amygdala in Braak II):") +
      scale_size_manual(values = c(Unchanged = 0.25, `Lower stage` = 1, `Higher stage` = 1, Discordant = 1), guide = "none") +
      guides(colour = guide_legend(nrow = 2, title.position = "top", override.aes = list(size = 2, alpha = 1))) +
      labs(title = sub(" \u2014.*", "", pp$labels$title), tag = LETTERS[k])
    pl[[length(pl) + 1]] <- pp
  }
  if (length(pl)) {
    head_p <- function(lab) ggplot() + annotate("text", x = 0.5, y = 0.5, label = lab, fontface = "bold", size = 3.6) + theme_void() +
      coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), clip = "off") + theme(plot.margin = margin(2, 0, 2, 0))
    heads <- lapply(COHL[coh_order], head_p)
    fig <- wrap_plots(c(heads, pl), ncol = length(coh_order), heights = c(0.13, rep(1, ceiling(length(pl) / length(coh_order))))) +
      plot_layout(guides = "collect") &
      theme(plot.tag = element_text(face = "bold", size = 10), legend.position = "top",
            legend.title = element_text(size = 7.5, face = "bold"), legend.text = element_text(size = 7))
    save_fig(fig, "Figure_clinical_by_stage_boxplots_both", 6.5, 9,
             legend = paste("Clinical measures by baseline Braak stage under the standard staging (amygdala in Braak III), TRIAD (left) and ADNI (right).",
                            "Boxes: median and IQR; brackets: each stage vs Braak 0 A- (clinical measures: linear model adjusted for age, sex,",
                            "education; centiloid: vs Braak 0, Wilcoxon), BH-FDR within panel; stages with n < 5 not drawn. Points: participants, at",
                            "their standard stage; coloured points are those whose stage changes when the amygdala is moved into Braak II.",
                            "Neuropsychiatric symptoms: MBI-C total (TRIAD), NPI total (ADNI)."))
  }
}
end_log()
