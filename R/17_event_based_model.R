# =============================================================================
# 17_event_based_model.R — data-driven ordering of regional tau abnormality (Figure 2)
#   Events (EBM_EVENTS): transentorhinal (Braak I), entorhinal (Braak II minus CA1, voxel-weighted),
#   CA1, amygdala, perirhinal, parahippocampal, [fusiform when extracted], Braak IV, V, VI.
#   Model (Fonteijn 2012 / Young 2014):
#     - per event, a 2-component Gaussian mixture (Mclust "V") fitted on the whole sample;
#       p(x | normal) = component 1, p(x | abnormal) = component 2, with the likelihood ratio held
#       constant beyond the component means (monotone tails); missing value -> likelihood 1
#     - sequence likelihood = prod_subjects sum_k 1/(N+1) prod_{i<=k} p(x_i|E) prod_{i>k} p(x_i|notE)
#     - maximum-likelihood sequence: greedy pairwise swaps from many random starts
#     - uncertainty: N_BOOT_EBM bootstrap resamples of participants (mixtures refitted each time)
#   Outputs: ML sequence + bootstrap positions, positional-variance matrix, pairwise order
#   probabilities, EBM stage by Braak stage and by diagnostic group (n < 5 suppressed), figure.
# =============================================================================
source("R/00_config.R"); source("R/functions.R")
if (!exists("EBM_VARIANT")) EBM_VARIANT <- "main"
EV  <- if (EBM_VARIANT == "lingual") EBM_EVENTS_LINGUAL else EBM_EVENTS
PFX <- if (EBM_VARIANT == "lingual") "P_ebm_lingual_" else "P_ebm_"
start_log(if (EBM_VARIANT == "lingual") "20_ebm_lingual" else "17_event_based_model")
datasets <- readRDS(file.path(DIR_DERIVED, "datasets.rds"))
EBM_SETS <- c(TRIAD_MK_main = "TRIAD ([\u00b9\u2078F]MK-6240)", ADNI_main = "ADNI ([\u00b9\u2078F]flortaucipir)",
              TRIAD_MK_blur = "TRIAD ([\u00b9\u2078F]MK-6240, 6 mm)")

# ---- likelihoods ------------------------------------------------------------------
event_lik <- function(x) {
  ok <- !is.na(x)
  m <- tryCatch(Mclust(x[ok], G = 2, modelNames = "V", verbose = FALSE), error = function(e) NULL)
  if (is.null(m)) return(NULL)
  mu <- m$parameters$mean; sdv <- sqrt(m$parameters$variance$sigmasq); o <- order(mu)
  mu <- unname(mu[o]); sdv <- unname(sdv[o]); pro <- unname(m$parameters$pro[o])
  lpn <- dnorm(x, mu[1], sdv[1], log = TRUE); lpe <- dnorm(x, mu[2], sdv[2], log = TRUE)
  r1 <- dnorm(mu[1], mu[2], sdv[2], log = TRUE) - dnorm(mu[1], mu[1], sdv[1], log = TRUE)
  r2 <- dnorm(mu[2], mu[2], sdv[2], log = TRUE) - dnorm(mu[2], mu[1], sdv[1], log = TRUE)
  lo <- ok & x < mu[1]; hi <- ok & x > mu[2]
  lpe[lo] <- lpn[lo] + r1                       # below the normal mean: ratio fixed at its value there
  lpn[hi] <- lpe[hi] - r2                       # above the abnormal mean: same on the other side
  lpn[!ok] <- 0; lpe[!ok] <- 0
  list(lpn = lpn, lpe = lpe, mu = mu, sd = sdv, pro = pro, snr = (mu[2] - mu[1]) / sqrt(sum(sdv^2)))
}
build_lik <- function(X) {
  L <- lapply(seq_len(ncol(X)), function(j) event_lik(X[, j]))
  if (any(vapply(L, is.null, TRUE))) return(NULL)
  list(LPN = sapply(L, `[[`, "lpn"), D = sapply(L, `[[`, "lpe") - sapply(L, `[[`, "lpn"),
       par = data.frame(event = colnames(X), mu_normal = sapply(L, function(l) l$mu[1]), mu_abnormal = sapply(L, function(l) l$mu[2]),
                        sd_normal = sapply(L, function(l) l$sd[1]), sd_abnormal = sapply(L, function(l) l$sd[2]),
                        prop_abnormal = sapply(L, function(l) l$pro[2]), separation = sapply(L, `[[`, "snr")))
}
lse_rows <- function(M) { mx <- apply(M, 1, max); mx + log(rowSums(exp(M - mx))) }
stage_ll <- function(lk, s) {                   # n x (N+1) log-likelihood of each stage k = 0..N
  cbind(0, t(apply(lk$D[, s, drop = FALSE], 1, cumsum))) + rowSums(lk$LPN)
}
seq_ll <- function(lk, s) sum(lse_rows(stage_ll(lk, s))) - nrow(lk$D) * log(length(s) + 1)
greedy <- function(lk, s) {
  best <- seq_ll(lk, s); N <- length(s)
  repeat {
    improved <- FALSE
    for (i in 1:(N - 1)) for (j in (i + 1):N) {
      t <- s; t[c(i, j)] <- s[c(j, i)]; v <- seq_ll(lk, t)
      if (v > best + 1e-9) { s <- t; best <- v; improved <- TRUE }
    }
    if (!improved) break
  }
  list(seq = s, ll = best)
}
fit_ebm <- function(lk, starts, n_random) {
  N <- ncol(lk$D)
  init <- c(starts, lapply(seq_len(n_random), function(i) sample.int(N)))
  fits <- lapply(init, function(s) greedy(lk, s))
  fits[[which.max(vapply(fits, `[[`, 0, "ll"))]]
}

# ---- per set ----------------------------------------------------------------------
pos_all <- list(); seq_all <- list()
for (nm in names(EBM_SETS)) {
  if (!nm %in% names(datasets)) { logp("Set ", nm, " not available: skipped."); next }
  d <- datasets[[nm]]
  ev <- names(EV)[vapply(names(EV), function(e) e %in% names(d) && mean(!is.na(d[[e]])) > 0.5, TRUE)]
  logp("\n##### EBM: ", nm, " (", EBM_SETS[nm], ") #####")
  miss <- setdiff(names(EV), ev)
  logp("Events used (", length(ev), "): ", paste(EV[ev], collapse = ", "),
       if (length(miss)) paste0("\nNot available (skipped): ", paste(EV[miss], collapse = ", ")) else "")
  X <- as.matrix(as.data.frame(d)[, ev]); colnames(X) <- ev
  keep <- rowSums(!is.na(X)) >= ceiling(0.5 * length(ev)); X <- X[keep, , drop = FALSE]
  logp("Participants with >= half of the events: n = ", nrow(X), " (excluded: ", sup_n(sum(!keep)), ")")
  # derived entorhinal: sanity check against transentorhinal (logged once per set)
  if (all(c("ento", "braak1") %in% ev)) {
    logp(sprintf("Derived entorhinal SUVR: median %.3f (IQR %.3f-%.3f); Spearman rho with Braak I = %.3f; with CA1 = %.3f",
                 median(X[, "ento"], na.rm = TRUE), quantile(X[, "ento"], .25, na.rm = TRUE), quantile(X[, "ento"], .75, na.rm = TRUE),
                 cor(X[, "ento"], X[, "braak1"], method = "spearman", use = "pair"),
                 cor(X[, "ento"], X[, "ca1"], method = "spearman", use = "pair")))
    nneg <- sum(X[, "ento"] <= 0, na.rm = TRUE)
    logp("Derived entorhinal SUVR <= 0: ", sup_n(nneg))
    check(nneg <= 0.01 * sum(!is.na(X[, "ento"])), "derived entorhinal SUVR <= 0 in at most 1% (masks nested: Braak II = CA1 + entorhinal)")
  }
  set.seed(SEED)
  lk <- build_lik(X)
  if (is.null(lk)) { logp("A mixture failed in the full sample: set skipped."); next }
  lk$par$event <- unname(EV[lk$par$event])
  logt(lk$par, "Event mixtures (normal / abnormal components)")
  save_tab(lk$par, paste0(PFX, "mixtures_", nm))
  ml <- fit_ebm(lk, list(seq_along(ev)), if (QUICK_TEST) 5 else 25)
  logp("Maximum-likelihood sequence: ", paste(EV[ev[ml$seq]], collapse = " -> "),
       sprintf("  (log-likelihood %.1f)", ml$ll))

  # bootstrap
  boots <- par_lapply(seq_len(N_BOOT_EBM), function(b) {
    set.seed(SEED + b)
    idx <- sample.int(nrow(X), replace = TRUE)
    lb <- build_lik(X[idx, , drop = FALSE]); if (is.null(lb)) return(NULL)
    fit_ebm(lb, list(ml$seq), if (QUICK_TEST) 1 else 4)$seq
  })
  ok <- !vapply(boots, is.null, TRUE)
  logp("Bootstrap: ", sum(ok), " of ", N_BOOT_EBM, " resamples converged.")
  B <- do.call(rbind, boots[ok])                              # rows: resamples; values: event index at each position
  P <- t(apply(B, 1, order))                                  # rows: resamples; P[b, e] = position of event e
  N <- length(ev)
  posmat <- sapply(seq_len(N), function(k) colMeans(P == k)) # event x position
  dimnames(posmat) <- list(unname(EV[ev]), seq_len(N))
  o <- ml$seq
  res <- data.frame(ml_position = seq_len(N), event = unname(EV[ev[o]]),
                    boot_mean_position = colMeans(P)[o],
                    boot_pos_2.5 = apply(P, 2, quantile, .025)[o], boot_pos_97.5 = apply(P, 2, quantile, .975)[o],
                    pct_boot_at_ml_position = round(100 * posmat[cbind(o, seq_len(N))], 1))
  logt(res, "EBM sequence (bootstrap positions)"); save_tab(res, paste0(PFX, "sequence_", nm))
  pm <- data.frame(event = rownames(posmat)[o], round(100 * posmat[o, , drop = FALSE], 1), check.names = FALSE)
  save_tab(pm, paste0(PFX, "positional_variance_", nm))
  # pairwise probabilities: P(row event occurs before column event)
  pw <- outer(seq_len(N), seq_len(N), Vectorize(function(i, j) if (i == j) NA else mean(P[, i] < P[, j])))
  dimnames(pw) <- list(unname(EV[ev]), unname(EV[ev]))
  pw <- pw[o, o]; save_tab(data.frame(before = rownames(pw), round(pw, 3), check.names = FALSE), paste0(PFX, "pairwise_", nm))
  key <- list(c("amyg", "prc"), c("amyg", "ca1"), c("ca1", "amyg"), c("amyg", "php"), c("amyg", "ento"),
              c("braak1", "amyg"), c("ento", "ca1"), c("amyg", "fus"), c("php", "fus"),
              c("php", "ling"), c("fus", "ling"), c("braak4", "ling"), c("braak5", "ling"), c("ling", "braak6"))
  kp <- do.call(rbind, lapply(key, function(k) if (all(k %in% ev))
    data.frame(comparison = paste(EV[k[1]], "before", EV[k[2]]),
               boot_probability = round(mean(P[, match(k[1], ev)] < P[, match(k[2], ev)]), 3))))
  logt(kp, "Key pairwise orderings (proportion of bootstrap resamples)"); save_tab(kp, paste0(PFX, "key_pairs_", nm))

  # subject staging (ML sequence, full-sample mixtures)
  SL <- stage_ll(lk, ml$seq); ebm_stage <- max.col(SL, ties.method = "first") - 1
  meta <- as.data.frame(d)[keep, , drop = FALSE]
  stg_f <- derived_path("staged", nm)
  if (file.exists(stg_f)) {
    st <- readRDS(stg_f)
    if (nrow(st) == nrow(d)) meta$stage <- st$stage[keep]
  }
  summ <- function(g) {
    out <- do.call(rbind, lapply(split(ebm_stage, g), function(v) {
      n <- length(v)
      if (n < SMALL_CELL) return(data.frame(n = sup_n(n), median = NA, q1 = NA, q3 = NA))
      data.frame(n = as.character(n), median = median(v), q1 = unname(quantile(v, .25)), q3 = unname(quantile(v, .75)))
    }))
    data.frame(group = rownames(out), out, row.names = NULL)
  }
  if (!is.null(meta$stage)) {
    s1 <- summ(factor(meta$stage, levels = c("0", 1:6, "DH", "DHS", "D")))
    logt(s1, "EBM stage by Braak stage (standard staging)"); save_tab(s1, paste0(PFX, "stage_by_braak_", nm))
    ord <- meta$stage %in% c("0", 1:6)
    logp(sprintf("Spearman rho, EBM stage vs Braak stage (ordinal stages, n = %d): %.3f",
                 sum(ord), cor(ebm_stage[ord], as.numeric(meta$stage[ord]), method = "spearman")))
  }
  s2 <- summ(factor(ifelse(is.na(meta$dx_group), "Unclassified", meta$dx_group)))
  logt(s2, "EBM stage by diagnostic group"); save_tab(s2, paste0(PFX, "stage_by_group_", nm))
  et <- table(factor(ebm_stage, levels = 0:N))
  logt(data.frame(ebm_stage = names(et), n = sup_n(as.integer(et))), "EBM stage distribution")

  pos_all[[nm]] <- data.frame(set = unname(EBM_SETS[nm]), event = rep(rownames(posmat)[o], N),
                              position = rep(seq_len(N), each = N), prob = as.vector(posmat[o, ]))
  pos_all[[nm]]$event <- factor(pos_all[[nm]]$event, levels = rev(rownames(posmat)[o]))
  seq_all[[nm]] <- data.frame(set = nm, res)
}
if (length(seq_all)) save_tab(do.call(rbind, seq_all), paste0(PFX, "sequence_all_sets"))

# ---- lingual variant: does adding lingual change the order of the other events? ----------
if (EBM_VARIANT == "lingual") {
  stab <- do.call(rbind, lapply(names(seq_all), function(nm) {
    f <- file.path(DIR_TABLES, paste0("P_ebm_sequence_", nm, ".csv"))
    if (!file.exists(f)) return(NULL)
    m0 <- fread(f)$event; m1 <- seq_all[[nm]]$event; m1o <- m1[m1 %in% m0]
    ling <- seq_all[[nm]][seq_all[[nm]]$event == EV["ling"], ]
    data.frame(set = nm, n_shared_events = length(m0), same_order_without_lingual = identical(m0, m1o),
               kendall_tau = cor(seq_along(m0), match(m0, m1o), method = "kendall"),
               lingual_ml_position = if (nrow(ling)) ling$ml_position else NA,
               lingual_boot_mean = if (nrow(ling)) ling$boot_mean_position else NA,
               lingual_pos_2.5 = if (nrow(ling)) ling$boot_pos_2.5 else NA, lingual_pos_97.5 = if (nrow(ling)) ling$boot_pos_97.5 else NA,
               ml_sequence = paste(m1, collapse = " -> "))
  }))
  if (!is.null(stab)) { logt(stab, "Main sequence vs sequence with lingual added"); save_tab(stab, "P_ebm_lingual_vs_main") }
}
# figure: R/18_figure_ebm.R (reads the saved positional-variance tables)
end_log()
