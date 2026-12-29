# =============================================================================
# 01_prepare.R — build one analysis dataset per cohort / analysis set
#   Output: derived/datasets.rds (participant-level; stays on the server)
#           output/tables/01_* (flow tables, coverage) and output/logs/01_prepare.log
# =============================================================================
source("R/00_config.R"); source("R/functions.R")
start_log("01_prepare")

read_input <- function(path) {
  stopifnot(file.exists(path))
  x <- fread(path, na.strings = c("", "NA"), data.table = FALSE)
  logp("Read ", basename(path), ": ", nrow(x), " rows, ", ncol(x), " columns")
  x
}
need_cols <- function(x, cols, cohort) {
  miss <- setdiff(cols, names(x))
  check(length(miss) == 0, paste0(cohort, ": all expected columns present",
                                  if (length(miss)) paste0(" — MISSING: ", paste(miss, collapse = ", ")) else ""))
}

# ---- Amyloid filling from the participant's other measurements -------------------------
# ids, dates (Date), cl (numeric, measured at that row's date). Returns cl (continuous, own or <= window),
# status (0/1, incl. the monotonic rule beyond the window) and source.
fill_amyloid <- function(ids, dates, cl) {
  cl_f <- cl; st <- ifelse(is.na(cl), NA, as.numeric(cl >= CL_CUTOFF))
  src <- ifelse(is.na(cl), NA, "own scan")
  obs <- which(!is.na(cl) & !is.na(dates))
  by_id <- split(obs, ids[obs])
  for (i in which(is.na(cl) & !is.na(dates))) {
    cand <- by_id[[as.character(ids[i])]]
    if (is.null(cand) || !length(cand)) next
    gap <- as.numeric(dates[cand] - dates[i])
    if (any(abs(gap) <= AMY_WINDOW_DAYS)) {
      j <- cand[which.min(abs(gap))]
      cl_f[i] <- cl[j]; st[i] <- as.numeric(cl[j] >= CL_CUTOFF); src[i] <- "other scan within window"
    } else if (any(gap < 0 & cl[cand] >= CL_CUTOFF)) { st[i] <- 1; src[i] <- "earlier A+ (beyond window)"
    } else if (any(gap > 0 & cl[cand] < CL_CUTOFF)) { st[i] <- 0; src[i] <- "later A- (beyond window)" }
  }
  list(cl = cl_f, status = st, source = src)
}

# ---- Test definitions ------------------------------------------------------------
TESTS_TRIAD <- data.frame(
  col = c("mbic_total_score", "npiq_severity_totalscore", "npiq_distress_totalscore", "gds_score", "gad_total_score_num",
          "face_name_total_ir", "face_name_total_dr", "logical_memory_imm_total_score_ir", "logical_mem_del_total_score_dr",
          "fcsrt_total_free_ir", "fcsrt_total_free_dr", "ravlt_trial_a6_raw", "ravlt_trial_a7_raw"),
  label = c("MBI-C total", "NPI-Q severity", "NPI-Q distress", "GDS (depression)", "GAD (anxiety)",
            "FNAME-9 IR", "FNAME-9 DR", "Logical memory IR", "Logical memory DR",
            "FCSRT free recall IR", "FCSRT free recall DR", "RAVLT IR", "RAVLT DR"),
  domain = c(rep("Behaviour", 5), rep("Memory", 8)),
  instrument = c("mbic", "npiq", "npiq", "gds", "gad", "face_name", "face_name", "lm_immediate", "lm_delayed",
                 "fcsrt", "fcsrt", "ravlt", "ravlt"),
  stringsAsFactors = FALSE)
TESTS_ADNI <- data.frame(
  col = c("gds_GDTOTAL", ADNI_BEHAV_MEASURE, "neurobat_LIMMTOTAL", "neurobat_LDELTOTAL", "neurobat_AVTOT6", "neurobat_AVDELTOT"),
  label = c("GDS (depression)", if (ADNI_BEHAV_MEASURE == "npi_NPITOTAL") "NPI total" else "NPI-Q total",
            "Logical memory IR", "Logical memory DR", "RAVLT IR", "RAVLT DR"),
  domain = c("Behaviour", "Behaviour", rep("Memory", 4)),
  instrument = c("gds", sub("_.*", "", ADNI_BEHAV_MEASURE), "neurobat", "neurobat", "neurobat", "neurobat"),
  stringsAsFactors = FALSE)
saveRDS(list(ADNI = TESTS_ADNI, TRIAD = TESTS_TRIAD), file.path(DIR_DERIVED, "tests.rds"))

roi_cols <- function(sfx) {
  base <- c(amyg = AMYG_COL, amyg_whole = AMYG_WHOLE_COL, ca1 = "suvr_ca1_bilat", prc = "suvr_prc_bilat",
            setNames(paste0("suvr_braak", 1:6), paste0("braak", 1:6)),
            braak2_amyg = "suvr_braak2_amyg", braak3_noamyg = "suvr_braak3_noamyg", php = "suvr_php_bilat")
  setNames(paste0(base, sfx), names(base))
}
sub_cols <- function(sfx) unlist(lapply(names(SUBREGION_VOXELS), function(s)
  paste0("suvr_amyg_", c("l", "r"), "_", s, sfx)))

add_rois <- function(out, raw, sfx) {
  rc <- roi_cols(sfx)
  for (nm in names(rc)) out[[nm]] <- as.numeric(raw[[rc[nm]]])
  for (s in names(SUBREGION_VOXELS)) {
    w <- SUBREGION_VOXELS[[s]]
    l <- as.numeric(raw[[paste0("suvr_amyg_l_", s, sfx)]]); r <- as.numeric(raw[[paste0("suvr_amyg_r_", s, sfx)]])
    out[[s]] <- (w["l"] * l + w["r"] * r) / sum(w)
  }
  out$ento <- (VOX_BRAAK2 * out$braak2 - VOX_CA1 * out$ca1) / (VOX_BRAAK2 - VOX_CA1)
  fc <- paste0(FUS_COL, sfx)                    # fusiform: optional until the mask is extracted
  out$fus <- if (fc %in% names(raw)) as.numeric(raw[[fc]]) else NA_real_
  lc <- paste0(LING_COL, sfx)
  out$ling <- if (lc %in% names(raw)) as.numeric(raw[[lc]]) else NA_real_
  out
}

# ---- Filtering with a flow table ------------------------------------------------
apply_flow <- function(raw, set_name, tracer, base_col, extra = list()) {
  steps <- list(); keep <- rep(TRUE, nrow(raw))
  add <- function(label, cond) {
    before <- sum(keep); keep <<- keep & cond
    steps[[length(steps) + 1]] <<- data.frame(step = label, n_remaining = sum(keep), n_removed = before - sum(keep))
  }
  steps[[1]] <- data.frame(step = "All scans in table", n_remaining = nrow(raw), n_removed = 0)
  add(paste0("Tracer == ", tracer), raw$tau_tracer %in% tracer)
  add(paste0(base_col, " == TRUE"), as_lgl(raw[[base_col]]) %in% TRUE)
  age <- as.numeric(raw$age_at_tau)
  add("Age at tau missing (excluded)", !is.na(age))
  add(paste0("Age at tau >= ", AGE_MIN), !is.na(age) & age >= AGE_MIN)
  for (lab in names(extra)) add(lab, extra[[lab]])
  flow <- do.call(rbind, steps); flow$set <- set_name
  flow$n_remaining <- sup_n(flow$n_remaining); flow$n_removed <- sup_n(flow$n_removed)
  list(keep = keep, flow = flow)
}

one_per_participant <- function(d, set_name) {
  dup <- sum(duplicated(d$id))
  ok <- check(dup == 0, paste0(set_name, ": one row per participant (duplicates: ", dup, ")"))
  if (!ok) { logp("  SYNTHETIC MODE: keeping the first row per participant."); d <- d[!duplicated(d$id), ] }
  d
}

# =============================================================================
# ADNI
# =============================================================================
hdr("ADNI: read and derive")
adni_raw <- read_input(PATH_ADNI)
need_cols(adni_raw, c(ID_COL, "tau_tracer", "baseline_after_qc", "baseline_sens_after_qc", "age_at_tau", "sex",
                      "education_years", "dx_DIAGNOSIS", "dx_PHASE", "amy_AMYLOID_STATUS", "amy_CENTILOIDS",
                      "amy_qc_flag", TESTS_ADNI$col, roi_cols(""), sub_cols(""), "npi_NPITOTAL", "npiq_NPISCORE"), "ADNI")

# Phase: dx_PHASE, fallback to the first non-missing other <key>_PHASE
phase_cols <- grep("_PHASE$", names(adni_raw), value = TRUE)
other_phase <- setdiff(phase_cols, "dx_PHASE")
logp("Phase columns used for fallback (in order): ", paste(other_phase, collapse = ", "))
adni_raw$phase <- adni_raw$dx_PHASE
adni_raw$phase_source <- ifelse(is.na(adni_raw$dx_PHASE), NA, "dx_PHASE")
for (pc in other_phase) {
  fill <- is.na(adni_raw$phase) & !is.na(adni_raw[[pc]])
  adni_raw$phase[fill] <- adni_raw[[pc]][fill]; adni_raw$phase_source[fill] <- pc
}

# Amyloid QC: flag 0 -> amyloid values missing
amy_value_cols <- grep("^amy_", names(adni_raw), value = TRUE)
amy_value_cols <- setdiff(amy_value_cols, c("amy_qc_flag", "amy_date", "amy_gap_days", "amy_matched"))
adni_raw$amy_qc_fail <- adni_raw$amy_qc_flag %in% 0
for (cc in amy_value_cols) adni_raw[[cc]][adni_raw$amy_qc_fail] <- NA
# Amyloid measurement date = tau date + gap (gap + = amyloid after tau)
amy_dt <- as.Date(adni_raw$tau_date) + as.numeric(adni_raw$amy_gap_days)
fa <- fill_amyloid(adni_raw[[ID_COL]], amy_dt, as.numeric(adni_raw$amy_CENTILOIDS))
adni_raw$cl_f <- fa$cl; adni_raw$amy24_f <- fa$status; adni_raw$amy_source <- fa$source

build_adni <- function(raw, keep, sfx = "") {
  r <- raw[keep, ]
  out <- data.frame(id = r[[ID_COL]], cohort = "ADNI", tracer = r$tau_tracer,
                    age = as.numeric(r$age_at_tau),
                    sex = factor(ifelse(r$sex %in% "Female", "Female", ifelse(r$sex %in% "Male", "Male", NA)), c("Female", "Male")),
                    educ = as.numeric(r$education_years),
                    clin = ifelse(r$dx_DIAGNOSIS %in% 1, "CU", ifelse(r$dx_DIAGNOSIS %in% c(2, 3), "CI", NA)),
                    sci_high_cdr = FALSE,
                    dx_detail = c("1" = "CN", "2" = "MCI", "3" = "Dementia")[as.character(r$dx_DIAGNOSIS)],
                    phase = r$phase, phase_source = r$phase_source,
                    amy_status_cohort = as.numeric(r$amy_AMYLOID_STATUS), cl = as.numeric(r$cl_f), cl_source = r$amy_source,
                    amy_tracer = r$amy_TRACER, amy_qc_flag = r$amy_qc_flag, amy_qc_fail = r$amy_qc_fail,
                    amy_gap = if ("amy_gap_days" %in% names(r)) as.numeric(r$amy_gap_days) else NA,
                    apoe4 = ifelse(is.na(r$APOE4), NA, as.numeric(r$APOE4 >= 1)),
                    mmse = as.numeric(r$mmse_MMSCORE), moca = as.numeric(r$moca_MOCA),
                    cdrsb = as.numeric(r$cdr_CDRSB), cdr_global = as.numeric(r$cdr_CDGLOBAL),
                    stringsAsFactors = FALSE)
  out$cl24 <- as.numeric(r$amy24_f)
  for (tc in unique(c(TESTS_ADNI$col, "npi_NPITOTAL", "npiq_NPISCORE"))) out[[tc]] <- as.numeric(r[[tc]])
  for (k in c("gds", "neurobat", "npi", "npiq", "dx", "mmse", "moca", "cdr")) {
    g <- paste0(k, "_gap_days"); if (g %in% names(r)) out[[paste0("gap_", k)]] <- as.numeric(r[[g]])
  }
  out$mbi_score <- out[[ADNI_BEHAV_MEASURE]]
  add_rois(out, r, sfx)
}

# =============================================================================
# TRIAD
# =============================================================================
hdr("TRIAD: read and derive")
triad_raw <- read_input(PATH_TRIAD)
need_cols(triad_raw, c(ID_COL, "tau_tracer", "baseline_after_qc", "baseline_sens_after_qc", "age_at_tau", "sex",
                       "education_years", TRIAD_DX_COL, "CL", "CL_amyloid_status", TESTS_TRIAD$col,
                       roi_cols(""), roi_cols("_blur"), sub_cols(""), sub_cols("_blur")), "TRIAD")

# Text scores "3: label" -> 3
text_report <- list()
for (tc in TESTS_TRIAD$col) {
  ps <- parse_score(triad_raw[[tc]])
  triad_raw[[tc]] <- ps$value
  text_report[[tc]] <- data.frame(column = tc, n_text_parsed = ps$n_text, n_unparseable = ps$n_bad)
}
text_report <- do.call(rbind, text_report)
logt(text_report[text_report$n_text_parsed > 0 | text_report$n_unparseable > 0, ], "TRIAD scores stored as text (all scans)")
check(all(text_report$n_unparseable == 0), "TRIAD: every non-missing test value parsed to a number")
save_tab(text_report, "01_TRIAD_text_scores_parsed")

# Diagnosis mapping
dx_raw <- triad_raw[[TRIAD_DX_COL]]
dx_used_fallback <- rep(FALSE, nrow(triad_raw))
if (!is.null(TRIAD_DX_FALLBACK_COL)) {
  dx_used_fallback <- is.na(dx_raw) & !is.na(triad_raw[[TRIAD_DX_FALLBACK_COL]])
  dx_raw[dx_used_fallback] <- triad_raw[[TRIAD_DX_FALLBACK_COL]][dx_used_fallback]
}
triad_raw$dx_label <- trimws(dx_raw)
triad_raw$dx_fallback <- dx_used_fallback
triad_raw$dx_map <- unname(TRIAD_DX_MAP[triad_raw$dx_label])
triad_raw$dx_mapped <- triad_raw$dx_label %in% names(TRIAD_DX_MAP)
cdr_g <- as.numeric(triad_raw$CDR)
is_sci <- triad_raw$dx_label %in% TRIAD_SCI_LABELS
triad_raw$sci_high_cdr <- is_sci & !is.na(cdr_g) & cdr_g >= TRIAD_SCI_MAX_CDR
triad_raw$sci_no_cdr <- is_sci & is.na(cdr_g)

apoe_str <- ifelse(is.na(triad_raw$apoe), triad_raw$APOE, triad_raw$apoe)

# Centiloid from neocortical AZD4694 SUVR when CL is missing (same row = same visit)
hdr("TRIAD centiloid from AZD4694")
triad_raw$cl_source <- ifelse(!is.na(triad_raw$CL), "CL column", NA)
if (TRIAD_AZD_COL %in% names(triad_raw)) {
  azd <- suppressWarnings(as.numeric(triad_raw[[TRIAD_AZD_COL]]))
  conv <- triad_cl_from_azd(azd)
  both <- !is.na(triad_raw$CL) & !is.na(azd)
  if (sum(both) >= SMALL_CELL) {
    dd <- conv[both] - triad_raw$CL[both]
    logp("  Rows with both CL and AZD4694: ", sup_n(sum(both)))
    logp("  Given equation (SUVR - 1.2152)/1.2881*100: median (converted - CL) = ", round(median(dd), 2),
         " CL | p01-p99 = ", round(quantile(dd, .01), 2), " to ", round(quantile(dd, .99), 2),
         " | agreement on CL >= ", CL_CUTOFF, ": ", round(100 * mean((conv[both] >= CL_CUTOFF) == (triad_raw$CL[both] >= CL_CUTOFF)), 1), "%")
    check(median(abs(dd)) < 1, "TRIAD: the AZD4694 equation reproduces the CL column (median |difference| < 1 CL)")
  }
  fill <- is.na(triad_raw$CL) & !is.na(azd)
  triad_raw$CL[fill] <- conv[fill]; triad_raw$cl_source[fill] <- "converted from AZD4694"
  logp("  CL filled from AZD4694 (all scans): ", sup_n(sum(fill)))
} else logp("  ", TRIAD_AZD_COL, " not in the table: no filling.")
ft <- fill_amyloid(triad_raw[[ID_COL]], as.Date(triad_raw$tau_date), as.numeric(triad_raw$CL))
triad_raw$cl_f <- ft$cl; triad_raw$amy24_f <- ft$status
triad_raw$cl_source <- ifelse(!is.na(triad_raw$cl_source), triad_raw$cl_source, ft$source)

# PET site / scanner
if (!is.null(TRIAD_SITE_COL) && TRIAD_SITE_COL %in% names(triad_raw)) {
  raw_site <- trimws(as.character(triad_raw[[TRIAD_SITE_COL]]))
  triad_raw$site_label <- unname(TRIAD_SITE_MAP[raw_site])
  logt(cat_table(raw_site, "raw site value"), "TRIAD site column (all scans)")
  unm <- unique(raw_site[!is.na(raw_site) & is.na(triad_raw$site_label)])
  check(length(unm) == 0, paste0("TRIAD: every site value is in TRIAD_SITE_MAP", if (length(unm)) paste0(" (unmapped: ", paste(unm, collapse = ", "), ")") else ""))
} else {
  triad_raw$site_label <- NULL
  logp("TRIAD site column '", TRIAD_SITE_COL %||% "", "' not found: site analyses will be skipped.")
}

# ---- TRIAD memory: RAVLT A6 vs A7 by data source, then multiple imputation (revised 2026-12-09) ----
#   Composite tests: LM (IR, DR), FCSRT free (IR, DR), RAVLT (A6, A7). A6 is missing for np_file scans.
#   One mice model per tracer (PMM, m = MI_M), all scans as rows (repeated scans treated as separate rows).
#   A6 model: predictors = A7, age, sex, education, diagnosis, A6_EXTRA_PRED, analysis ROI SUVRs. Imputed A6 enters the
#   composite where A7 is observed, and where the whole RAVLT test is missing but the composite is computed (>= 2 other tests).
#   Other subscores: as before (all other variables as predictors, incl. centiloid).
blq <- triad_raw$baseline_after_qc %in% c(TRUE, "TRUE", 1)
trc_sets <- function() {
  s <- lapply(sort(unique(na.omit(triad_raw$tau_tracer))), function(t) list(name = t, rows = triad_raw$tau_tracer %in% t))
  if (!is.null(triad_raw$site_label)) {
    mk <- grep("MK", unique(na.omit(triad_raw$tau_tracer)), value = TRUE)
    if (length(mk)) s <- c(s, list(list(name = paste0(mk[1], " (", paste(TRIAD_MAIN_SITES, collapse = "/"), ")"),
                                        rows = triad_raw$tau_tracer %in% mk[1] & triad_raw$site_label %in% TRIAD_MAIN_SITES)))
  }
  s
}
a6 <- suppressWarnings(as.numeric(triad_raw[[A6_COL]])); a7 <- suppressWarnings(as.numeric(triad_raw[[A7_COL]]))
has_src <- "ravlt_source" %in% names(triad_raw)
src <- if (has_src) trimws(as.character(triad_raw$ravlt_source)) else rep(NA_character_, nrow(triad_raw))

hdr("TRIAD memory: RAVLT source, baselines after QC")
if (has_src) {
  tb <- do.call(rbind, lapply(trc_sets(), function(S) { r <- S$rows & blq
    data.frame(set = S$name, source = c(sort(unique(na.omit(src[r]))), "(missing)"),
               n_scans = sup_n(c(vapply(sort(unique(na.omit(src[r]))), function(v) sum(src[r] %in% v), 0), sum(is.na(src[r])))),
               n_A7 = sup_n(c(vapply(sort(unique(na.omit(src[r]))), function(v) sum(src[r] %in% v & !is.na(a7[r])), 0), sum(is.na(src[r]) & !is.na(a7[r])))),
               n_A6 = sup_n(c(vapply(sort(unique(na.omit(src[r]))), function(v) sum(src[r] %in% v & !is.na(a6[r])), 0), sum(is.na(src[r]) & !is.na(a6[r])))))
  }))
  logt(tb, "RAVLT source x tracer (n scans; n with A7; n with A6)")
} else logp("Column 'ravlt_source' not found: source test and source predictor skipped.")

hdr("TRIAD memory: does A6 ~ A7 differ by source? (scans with both A6 and A7)")
if (has_src) {
  src_test <- function(rows, label) {
    k <- rows & !is.na(a6) & !is.na(a7) & src %in% RAVLT_SRC_COMPARE
    n_s <- vapply(RAVLT_SRC_COMPARE, function(v) sum(k & src %in% v), 0)
    out <- data.frame(set = label, n_total = sup_n(sum(k)), n_sheet = sup_n(n_s[1]), n_other = sup_n(n_s[2]),
                      other_source = RAVLT_SRC_COMPARE[2], r2_A6_on_A7 = NA, slope_sheet = NA, slope_other = NA,
                      interaction = NA, int_lo = NA, int_hi = NA, p_interaction = NA, intercept_diff = NA, p_intercept_diff = NA)
    if (any(n_s < 5)) { out$note <- "a source has < 5 scans: not tested"; return(out) }
    dd <- data.frame(a6 = a6[k], a7 = a7[k], s = factor(src[k], RAVLT_SRC_COMPARE))
    f0 <- lm(a6 ~ a7, dd); f <- lm(a6 ~ a7 * s, dd); cf <- summary(f)$coefficients; ci <- confint(f)
    it <- grep(":", rownames(cf), value = TRUE); sl <- grep("^s", rownames(cf), value = TRUE)[1]
    out$r2_A6_on_A7 <- round(summary(f0)$r.squared, 3)
    out$slope_sheet <- round(cf["a7", 1], 3); out$slope_other <- round(cf["a7", 1] + cf[it, 1], 3)
    out$interaction <- round(cf[it, 1], 3); out$int_lo <- round(ci[it, 1], 3); out$int_hi <- round(ci[it, 2], 3)
    out$p_interaction <- signif(cf[it, 4], 3)
    out$intercept_diff <- round(cf[sl, 1], 3); out$p_intercept_diff <- signif(cf[sl, 4], 3); out$note <- ""
    out
  }
  st <- do.call(rbind, c(list(src_test(blq, "All tracers, baselines after QC"), src_test(rep(TRUE, nrow(triad_raw)), "All tracers, all scans")),
                         lapply(trc_sets(), function(S) src_test(S$rows & blq, paste0(S$name, ", baselines after QC")))))
  logt(st, "lm(A6 ~ A7 * source): slope per source and A7 x source interaction (intercept_diff = other - sheet at A7 = 0)")
  save_tab(st, "M_ravlt_A6_A7_by_source")
}

hdr("TRIAD memory: multiple imputation of the composite's subscores")
if (!requireNamespace("mice", quietly = TRUE)) stop("Package 'mice' is required for the memory composite: install.packages('mice')")
mem_sub <- unique(unlist(MEM_TESTS$TRIAD)); mem_all <- unique(c(mem_sub, A6_COL, A7_COL))
roi_main <- roi_cols("")[c("amyg", "ca1", "prc", paste0("braak", 1:6))]
extra <- intersect(A6_EXTRA_PRED, names(triad_raw))
if (length(setdiff(A6_EXTRA_PRED, extra))) logp("A6 predictors not found (skipped): ", paste(setdiff(A6_EXTRA_PRED, extra), collapse = ", "))
for (cc in mem_all) for (k in seq_len(MI_M)) triad_raw[[paste0("mi_", cc, "_", k)]] <- NA_real_
SHARE <- list()
for (trc in unique(na.omit(triad_raw$tau_tracer))) {
  rows <- which(triad_raw$tau_tracer %in% trc)
  X <- data.frame(lapply(triad_raw[rows, mem_all], function(v) suppressWarnings(as.numeric(v))), age = as.numeric(triad_raw$age_at_tau[rows]),
                  male = as.numeric(tolower(triad_raw$sex[rows]) %in% "male"), educ = as.numeric(triad_raw$education_years[rows]),
                  clin = factor(triad_raw$dx_map[rows]), cl = as.numeric(triad_raw$cl_f[rows]),
                  lapply(triad_raw[rows, unname(roi_main)], as.numeric))
  for (e in extra) { v <- trimws(as.character(triad_raw[[e]][rows])); v[is.na(v) | v == ""] <- "missing"; X[[e]] <- factor(v) }
  names(X) <- make.names(names(X)); A6 <- make.names(A6_COL); A7 <- make.names(A7_COL)
  pres <- mem_present(data.frame(lapply(triad_raw[rows, mem_all], function(v) suppressWarnings(as.numeric(v))), check.names = FALSE), "TRIAD")
  elig <- rowSums(pres) >= MEM_MIN_TESTS[["TRIAD"]]
  # every missing value is imputed (keeps the chained equations complete); the composite USES imputed A6 only where
  # A7 is observed or the whole RAVLT test is imputed (memory_composite: NA unless >= 2 tests present)
  meth <- mice::make.method(X); meth[] <- ""; meth[names(X)[colSums(is.na(X)) > 0]] <- "pmm"
  for (e in make.names(extra)) meth[e] <- ""            # complete factors (explicit "missing" level)
  pm <- mice::make.predictorMatrix(X)
  pm[A6, ] <- 0; pm[A6, intersect(c(A7, "age", "male", "educ", "clin", make.names(extra), make.names(unname(roi_main))), colnames(pm))] <- 1
  for (v in setdiff(names(X), A6)) pm[v, make.names(extra)] <- 0   # source/language enter the A6 model only (as specified)
  imp <- suppressWarnings(mice::mice(X, m = MI_M, maxit = MI_MAXIT, method = meth, predictorMatrix = pm,
                                     seed = SEED, printFlag = FALSE))
  for (k in seq_len(MI_M)) { cmp <- mice::complete(imp, k)
    for (cc in mem_all) triad_raw[rows, paste0("mi_", cc, "_", k)] <- cmp[[make.names(cc)]] }
  bl <- blq[rows]; nt <- rowSums(pres)
  logp(trc, " baselines after QC: tests present 3 = ", sup_n(sum(bl & nt == 3)), " | 2 (third imputed) = ", sup_n(sum(bl & nt == 2)),
       " | <= 1 (no composite) = ", sup_n(sum(bl & nt <= 1)))
  for (S in Filter(function(S) any(S$rows[rows]), trc_sets())) {
    r <- S$rows[rows] & bl & elig; ra <- S$rows[rows] & bl & !is.na(X[[A7]]); na6 <- sum(ra & is.na(X[[A6]]))
    n_rav <- sum(r & !is.na(X[[A7]])); n_imp <- sum(r & !is.na(X[[A7]]) & is.na(X[[A6]]))
    SHARE[[length(SHARE) + 1]] <- data.frame(set = S$name,
      all_bl_with_A7 = sup_n(sum(ra)), all_bl_A6_missing = sup_n(na6), pct_all = if (sum(ra) >= 5) round(100 * na6 / sum(ra), 1) else NA,
      n_composite = sup_n(sum(r)), n_with_A7 = sup_n(n_rav),
      n_A6_imputed = sup_n(n_imp), pct_A6_imputed_of_A7 = if (n_rav >= 5) round(100 * n_imp / n_rav, 1) else NA,
      pct_A6_imputed_of_composite = if (sum(r) >= 5) round(100 * n_imp / sum(r), 1) else NA,
      n_RAVLT_test_imputed = sup_n(sum(r & is.na(X[[A7]]))))
  }
}
if (length(SHARE)) { sh <- do.call(rbind, SHARE); logt(sh, "A6 missing/imputed share (all_bl_*: all baselines after QC with A7; n_*: baselines with a composite)"); save_tab(sh, "M_memory_imputed_share") }

build_triad <- function(raw, keep, sfx = "") {
  r <- raw[keep, ]; a <- apoe_str[keep]
  out <- data.frame(id = r[[ID_COL]], cohort = "TRIAD", tracer = r$tau_tracer,
                    age = as.numeric(r$age_at_tau),
                    sex = factor(ifelse(tolower(r$sex) %in% "female", "Female", ifelse(tolower(r$sex) %in% "male", "Male", NA)), c("Female", "Male")),
                    educ = as.numeric(r$education_years),
                    clin = r$dx_map, dx_detail = r$dx_label, dx_fallback = r$dx_fallback,
                    dx_mapped = r$dx_mapped, sci_high_cdr = r$sci_high_cdr, sci_no_cdr = r$sci_no_cdr,
                    phase = NA_character_,
                    amy_status_cohort = as.numeric(r$CL_amyloid_status), cl = as.numeric(r$cl_f), cl_source = r$cl_source,
                    apoe4 = ifelse(is.na(a), NA, as.numeric(grepl("E4", a))),
                    mmse = as.numeric(r$MMSE), moca = as.numeric(r$MOCA),
                    cdrsb = as.numeric(r$CDR_SOB), cdr_global = as.numeric(r$CDR),
                    mri_gap = as.numeric(r$mri_gap_days),
                    site = if (is.null(r$site_label)) NA_character_ else r$site_label,
                    stringsAsFactors = FALSE)
  out$cl24 <- as.numeric(r$amy24_f)
  for (tc in TESTS_TRIAD$col) out[[tc]] <- as.numeric(r[[tc]])
  for (mc in grep("^mi_", names(r), value = TRUE)) out[[mc]] <- as.numeric(r[[mc]])
  for (k in unique(TESTS_TRIAD$instrument)) {
    g <- paste0(k, "_gap_days"); if (g %in% names(r)) out[[paste0("gap_", k)]] <- as.numeric(r[[g]])
  }
  out$mbi_score <- out[[TRIAD_MBI_MEASURE]]
  add_rois(out, r, sfx)
}

# =============================================================================
# Groups: CU / CI A+ / CI A- (Table 1, figures) and the CU-vs-CI split
# =============================================================================
add_groups <- function(d, cohort) {
  d$amy_status <- d$cl24                       # main amyloid status = centiloid >= CL_CUTOFF (both cohorts)
  amy <- d$amy_status
  impaired <- d$clin %in% c("AD", "NAD", "CI")
  cu <- d$clin %in% "CU" & !(d$sci_high_cdr %in% TRUE)
  d$dx_group <- ifelse(cu, "CU",
                ifelse(impaired & amy %in% 1, "CI A+",
                ifelse(impaired & amy %in% 0, "CI A-",
                ifelse(impaired, "CI, amyloid unknown", "Unclassified"))))
  d$dx <- if (cohort == "ADNI") ifelse(cu, "CU", ifelse(impaired, "CI", NA)) else
    ifelse(cu, "CU", ifelse(d$clin %in% "AD" & d$cl24 %in% 1, "CI", NA))   # TRIAD CI = AD spectrum with CL >= 24
  d
}

# =============================================================================
# Analysis sets
# =============================================================================
SETS <- list(
  ADNI_main      = list(cohort = "ADNI",  tracer = "AV1451", base = "baseline_after_qc",      sfx = ""),
  ADNI_qcsens    = list(cohort = "ADNI",  tracer = "AV1451", base = "baseline_sens_after_qc", sfx = ""),
  ADNI_adni3     = list(cohort = "ADNI",  tracer = "AV1451", base = "baseline_after_qc",      sfx = "", adni3 = TRUE),
  TRIAD_MK_main  = list(cohort = "TRIAD", tracer = "MK6240", base = "baseline_after_qc",      sfx = "",      site = TRIAD_MAIN_SITES),
  TRIAD_MK_qcsens= list(cohort = "TRIAD", tracer = "MK6240", base = "baseline_sens_after_qc", sfx = "",      site = TRIAD_MAIN_SITES),
  TRIAD_MK_blur  = list(cohort = "TRIAD", tracer = "MK6240", base = "baseline_after_qc",      sfx = "_blur", site = TRIAD_MAIN_SITES),
  TRIAD_AV_main  = list(cohort = "TRIAD", tracer = "AV1451", base = "baseline_after_qc",      sfx = "",      site = TRIAD_FTP_SITES),
  TRIAD_AV_blur  = list(cohort = "TRIAD", tracer = "AV1451", base = "baseline_after_qc",      sfx = "_blur", site = TRIAD_FTP_SITES),
  ADNI_MK        = list(cohort = "ADNI",  tracer = "MK",     base = "baseline_after_qc",      sfx = "")
)

datasets <- list(); flows <- list()
MBI_CUT_MAIN <- list()   # top-quintile cut-off from each cohort's main set, reused by its sensitivity sets
SET_ORDER <- c(intersect(c("ADNI_main", "TRIAD_MK_main"), names(SETS)), setdiff(names(SETS), c("ADNI_main", "TRIAD_MK_main")))
for (nm in SET_ORDER) {
  s <- SETS[[nm]]
  raw <- if (s$cohort == "ADNI") adni_raw else triad_raw
  extra <- list()
  if (isTRUE(s$adni3)) extra[["Phase == ADNI3"]] <- raw$phase %in% "ADNI3"
  if (!is.null(s$site)) {
    if (is.null(raw$site_label)) { logp("  ", nm, ": no site column -> site filter NOT applied.") }
    else extra[[paste("Site in:", paste(s$site, collapse = ", "))]] <- raw$site_label %in% s$site
  }
  if (s$cohort == "TRIAD" && length(TRIAD_DX_EXCLUDE))
    extra[[paste("Excluded diagnosis:", paste(TRIAD_DX_EXCLUDE, collapse = ", "))]] <- !(raw$dx_label %in% TRIAD_DX_EXCLUDE)
  fl <- apply_flow(raw, nm, s$tracer, s$base, extra)
  d <- if (s$cohort == "ADNI") build_adni(raw, fl$keep, s$sfx) else build_triad(raw, fl$keep, s$sfx)
  d <- one_per_participant(d, nm)
  d <- add_groups(d, s$cohort)
  # MBI flag
  cut <- if (s$cohort == "ADNI") ADNI_MBI_CUTOFF else TRIAD_MBI_CUTOFF
  if (is.na(cut) && !is.null(MBI_CUT_MAIN[[s$cohort]])) {
    cut <- MBI_CUT_MAIN[[s$cohort]]; logp("  ", nm, ": MBI cut-off from the main set = ", cut)
  } else if (is.na(cut)) {
    cu_scores <- d$mbi_score[d$dx %in% "CU" & !is.na(d$mbi_score)]
    q80 <- unname(quantile(cu_scores, 0.8, type = 1))
    cut <- min(cu_scores[cu_scores > q80], q80 + 1)   # MBI+ = score above the CU 80th percentile (at most 20% of CU)
    logp("  ", nm, ": top-quintile MBI cut-off among CU: 80th percentile = ", q80, " -> MBI+ = score >= ", cut,
         " (", round(100 * mean(cu_scores >= cut), 1), "% of ", length(cu_scores), " CU)")
  }
  d$mbi <- ifelse(is.na(d$mbi_score), NA, as.numeric(d$mbi_score >= cut))
  attr(d, "mbi_cutoff") <- cut
  if (nm %in% c("ADNI_main", "TRIAD_MK_main")) MBI_CUT_MAIN[[s$cohort]] <- cut
  attr(d, "meta") <- s
  datasets[[nm]] <- d; flows[[nm]] <- fl$flow
}
datasets <- datasets[intersect(names(SETS), names(datasets))]; flows <- flows[intersect(names(SETS), names(flows))]   # original set order

# Composition of TRIAD MK-6240 baselines by site (why the main sets are restricted to MNI)
if (!is.null(triad_raw$site_label)) {
  fl_all <- apply_flow(triad_raw, "TRIAD_MK_allsites", "MK6240", "baseline_after_qc",
                       list(`Excluded diagnosis` = !(triad_raw$dx_label %in% TRIAD_DX_EXCLUDE)))
  da <- add_groups(build_triad(triad_raw, fl_all$keep, ""), "TRIAD")
  comp <- do.call(rbind, lapply(unname(TRIAD_SITE_MAP), function(s) { x <- da[da$site %in% s, ]; n <- nrow(x)
    data.frame(site = s, n = sup_n(n), CU = n_pct(sum(x$dx_group == "CU"), n), CI_Apos = n_pct(sum(x$dx_group == "CI A+"), n),
               CI_Aneg = n_pct(sum(x$dx_group == "CI A-"), n), with_centiloid = n_pct(sum(!is.na(x$cl)), n),
               with_MBI_C = n_pct(sum(!is.na(x$mbi_score)), n)) }))
  hdr("TRIAD MK-6240 baselines (age >= 50) by site"); logt(comp); save_tab(comp, "01_TRIAD_site_composition")
  # All-site blurred set: input for 24_site_pooling_check.R (should the main TRIAD set pool MNI + CONC + VMED?)
  saveRDS(add_groups(build_triad(triad_raw, fl_all$keep, "_blur"), "TRIAD"), file.path(DIR_DERIVED, "triad_allsites_blur.rds"))
}

hdr("Flow tables")
flow_all <- do.call(rbind, flows)
for (nm in names(flows)) logt(flows[[nm]], nm)
save_tab(flow_all, "01_flow_tables")

# =============================================================================
# Diagnostics on the analysis sets
# =============================================================================
hdr("Diagnostics — main analysis sets")
for (nm in c("ADNI_main", "TRIAD_MK_main", "TRIAD_AV_blur", "ADNI_MK")) {
  d <- datasets[[nm]]
  hdr(nm, "— n =", nrow(d))
  logt(cat_table(d$sex, "sex"), "sex")
  logt(cat_table(d$dx, "CU/CI"), "CU/CI")
  logt(cat_table(d$dx_group, "group"), paste0("Group (CU / CI A+ / CI A-; centiloid >= ", CL_CUTOFF, ")"))
  logt(cat_table(d$dx_detail, "diagnosis label"), "diagnosis label")
  logt(cat_table(d$amy_status_cohort, "cohort-specific amyloid status"), "cohort-specific amyloid status (sensitivity)")
  logt(cat_table(d$cl24, paste0("centiloid >= ", CL_CUTOFF)), "centiloid cut-off")
  logt(cat_table(d$cl_source, "amyloid source"), "Amyloid source (own scan / AZD4694 conversion / other scan within 1 year / monotonic rule)")
  rng <- t(sapply(c("age", "educ", "cl", GMM_ROIS), function(v) num_summary(d[[v]])))
  logt(cbind(variable = rownames(rng), round(as.data.frame(rng), 3)), "Value ranges (p01/p99 instead of min/max)")
  logp("  MBI cut-off used: ", attr(d, "mbi_cutoff"))
}

hdr("ADNI specifics (ADNI_main)")
d <- datasets$ADNI_main
ph <- data.frame(source = c("dx_PHASE", "fallback (other _PHASE)", "no phase"),
                 n = sup_n(c(sum(d$phase_source %in% "dx_PHASE"),
                             sum(!is.na(d$phase_source) & d$phase_source != "dx_PHASE"),
                             sum(is.na(d$phase)))))
logt(ph, "Phase source"); save_tab(ph, "01_ADNI_phase_source")
logt(cat_table(d$phase_source[!is.na(d$phase_source) & d$phase_source != "dx_PHASE"], "fallback column"), "Fallback column used")
logt(cat_table(d$phase, "phase"), "Phase")
amyqc <- data.frame(amy_qc_flag = c("2 pass", "1 partial pass", "0 fail (set missing)", "-1 not assessed", "no amyloid scan"),
                    n = sup_n(c(sum(d$amy_qc_flag %in% 2), sum(d$amy_qc_flag %in% 1), sum(d$amy_qc_flag %in% 0),
                                sum(d$amy_qc_flag %in% -1), sum(is.na(d$amy_qc_flag)))))
logt(amyqc, "Amyloid visual QC"); save_tab(amyqc, "01_ADNI_amyloid_qc")
logt(cat_table(d$amy_tracer, "amyloid tracer"), "Amyloid tracer")
logt(t(num_summary(abs(d$amy_gap))), "|tau-amyloid gap| (days)")

# Checkpoint 2: NPI vs NPI-Q coverage by phase
cov_rows <- list()
for (ph_ in c("ADNI3", "ADNI4", "other/missing", "all")) {
  sel <- if (ph_ == "all") rep(TRUE, nrow(d)) else if (ph_ == "other/missing") !(d$phase %in% c("ADNI3", "ADNI4")) else d$phase %in% ph_
  dd <- d[sel, ]
  for (m in c("npi_NPITOTAL", "npiq_NPISCORE", "neurobat_LIMMTOTAL", "neurobat_LDELTOTAL", "neurobat_AVTOT6", "gds_GDTOTAL")) {
    k <- sum(!is.na(dd[[m]]))
    kcu <- sum(!is.na(dd[[m]]) & dd$dx %in% "CU")
    cov_rows[[length(cov_rows) + 1]] <- data.frame(phase = ph_, measure = m, n_in_phase = sup_n(nrow(dd)),
      n_available = sup_n(k), pct_available = if (nrow(dd) && (k == 0 || k >= SMALL_CELL)) round(100 * k / nrow(dd), 1) else NA,
      n_CU_available = sup_n(kcu),
      CU_pct_at_or_above_2 = if (kcu >= SMALL_CELL && m %in% c("npi_NPITOTAL", "npiq_NPISCORE")) round(100 * mean(dd[[m]][dd$dx %in% "CU" & !is.na(dd[[m]])] >= 2), 1) else NA,
      CU_p80 = if (kcu >= SMALL_CELL && m %in% c("npi_NPITOTAL", "npiq_NPISCORE")) unname(quantile(dd[[m]][dd$dx %in% "CU" & !is.na(dd[[m]])], .8)) else NA)
  }
}
cov <- do.call(rbind, cov_rows)
logt(cov, "CHECKPOINT 2 — behavioural / memory measure coverage by phase (ADNI_main)")
save_tab(cov, "01_ADNI_checkpoint2_measure_coverage")

hdr("TRIAD specifics (TRIAD_MK_main)")
d <- datasets$TRIAD_MK_main
logp("  Diagnosis taken from fallback column ", TRIAD_DX_FALLBACK_COL %||% "(none)", ": ", sup_n(sum(d$dx_fallback)))
um <- d$dx_detail[!d$dx_mapped & !is.na(d$dx_detail)]
um_tab <- if (length(um)) { t <- table(um); data.frame(label = names(t), n = sup_n(as.integer(t))) } else data.frame(label = character(), n = character())
logt(um_tab, "Diagnosis labels NOT in TRIAD_DX_MAP (excluded from CU/CI; extend the map in 00_config.R)")
save_tab(um_tab, "01_TRIAD_unmapped_dx_labels")
logp("  Missing diagnosis label: ", sup_n(sum(is.na(d$dx_detail))))
logp("  SCI/SCC with CDR >= ", TRIAD_SCI_MAX_CDR, " (unclassified): ", sup_n(sum(d$sci_high_cdr)))
logp("  SCI/SCC with missing CDR (kept as CU): ", sup_n(sum(d$sci_no_cdr)))
xt <- table(clinical = ifelse(is.na(d$clin), "unmapped", d$clin), group = d$dx_group)
xtd <- as.data.frame.matrix(xt); xtd[] <- lapply(xtd, sup_n); logt(cbind(clinical = rownames(xtd), xtd), "Clinical category x group")
xt2 <- table(clinical = ifelse(is.na(d$clin), "unmapped", d$clin), CU_vs_CI_split = ifelse(is.na(d$dx), "excluded", d$dx))
xtd2 <- as.data.frame.matrix(xt2); xtd2[] <- lapply(xtd2, sup_n); logt(cbind(clinical = rownames(xtd2), xtd2), "Clinical category x CU-vs-CI split (CI = AD spectrum with CL >= 24)")
xa <- as.data.frame.matrix(table(CL_amyloid_status = addNA(factor(d$amy_status_cohort)), CL_ge_24 = addNA(factor(d$cl24))))
xa[] <- lapply(xa, sup_n); logt(cbind(CL_amyloid_status = rownames(xa), xa), "TRIAD CL_amyloid_status (rows) vs centiloid >= 24 (columns)")
mapped_tab <- aggregate(id ~ dx_detail + clin + dx_group, data = transform(d, clin = ifelse(is.na(clin), "unmapped", clin)), FUN = length)
names(mapped_tab)[4] <- "n"; mapped_tab$n <- sup_n(mapped_tab$n)
logt(mapped_tab[order(mapped_tab$clin, mapped_tab$dx_group), ], "Diagnosis label -> clinical category -> group")
save_tab(mapped_tab, "01_TRIAD_dx_mapping_counts")
logt(t(num_summary(abs(d$mri_gap))), "|scan - visit MRI gap| (days)")

hdr("Instrument coverage and scan-assessment gaps (main sets)")
tests_all <- list(ADNI = TESTS_ADNI, TRIAD = TESTS_TRIAD)
cov_i <- do.call(rbind, lapply(c("ADNI_main", "TRIAD_MK_main"), function(nm) {
  d <- datasets[[nm]]; tt <- tests_all[[attr(d, "meta")$cohort]]
  do.call(rbind, lapply(seq_len(nrow(tt)), function(i) {
    has <- !is.na(d[[tt$col[i]]]); g <- d[[paste0("gap_", tt$instrument[i])]]
    g <- if (is.null(g)) rep(NA, nrow(d)) else g
    data.frame(set = nm, test = tt$label[i], column = tt$col[i], n_available = sup_n(sum(has)),
               pct = if (sum(has) == 0 || sum(has) >= SMALL_CELL) round(100 * mean(has), 1) else NA,
               median_gap_days = if (sum(has) >= SMALL_CELL) median(g[has], na.rm = TRUE) else NA,
               iqr_gap = if (sum(has) >= SMALL_CELL) paste(round(quantile(g[has], c(.25, .75), na.rm = TRUE)), collapse = " to ") else NA)
  }))
}))
logt(cov_i); save_tab(cov_i, "01_instrument_coverage")

# =============================================================================
# TRIAD head-to-head pairs: MK-6240 and flortaucipir in the same participant
# =============================================================================
hdr("TRIAD head-to-head MK-6240 vs flortaucipir pairs")
ok_scan <- as_lgl(triad_raw$include_main) %in% TRUE
dt <- as.Date(triad_raw$tau_date)
site_ok <- function(s) if (is.null(s) || is.null(triad_raw$site_label)) rep(TRUE, nrow(triad_raw)) else triad_raw$site_label %in% s
not_excl <- !(triad_raw$dx_label %in% TRIAD_DX_EXCLUDE)
mk_all <- which(ok_scan & not_excl & triad_raw$tau_tracer %in% "MK6240")
mk_i <- mk_all[site_ok(TRIAD_MAIN_SITES)[mk_all]]
av_all <- which(ok_scan & not_excl & triad_raw$tau_tracer %in% "AV1451")
if (DATA_MODE == "synthetic" && length(intersect(triad_raw[[ID_COL]][mk_i], triad_raw[[ID_COL]][av_all])) == 0) {
  # Synthetic IDs are unique per row, so no real pairs exist: build pseudo-pairs ONLY to test the code.
  logp("  SYNTHETIC MODE: no participant has both tracers; building pseudo-pairs to exercise the code.")
  k <- min(length(mk_i), length(av_all)); triad_raw[[ID_COL]][av_all[seq_len(k)]] <- triad_raw[[ID_COL]][mk_i[seq_len(k)]]
  dt[av_all[seq_len(k)]] <- dt[mk_i[seq_len(k)]] + 30
}
make_pairs <- function(mk_sites, ftp_sites, tag, same_site = TRUE) {
  mk_i <- mk_all[site_ok(mk_sites)[mk_all]]
  av_i <- av_all[site_ok(ftp_sites)[av_all]]
  logp("\n  [", tag, "] MK-6240 scans from: ", paste(mk_sites %||% "all sites", collapse = ", "),
       " | FTP scans from: ", paste(ftp_sites %||% "all sites", collapse = ", "), if (same_site) " | same-site pairs only" else "")
  ids <- intersect(triad_raw[[ID_COL]][mk_i], triad_raw[[ID_COL]][av_i])
  pairs <- do.call(rbind, lapply(ids, function(id) {
    m <- mk_i[triad_raw[[ID_COL]][mk_i] == id]; a <- av_i[triad_raw[[ID_COL]][av_i] == id]
    g <- abs(outer(as.numeric(dt[m]), as.numeric(dt[a]), "-"))
    if (same_site && !is.null(triad_raw$site_label))
      g[outer(triad_raw$site_label[m], triad_raw$site_label[a], "!=") %in% TRUE] <- NA
    if (all(is.na(g))) return(NULL)
    w <- which(g == min(g, na.rm = TRUE), arr.ind = TRUE)[1, ]
    data.frame(mk = m[w[1]], av = a[w[2]], gap = as.numeric(dt[a[w[2]]] - dt[m[w[1]]]))
  }))
  in_win <- if (is.null(pairs)) logical(0) else abs(pairs$gap) <= H2H_MAX_GAP_DAYS
  pairs <- if (is.null(pairs)) NULL else pairs[in_win, ]
  age_ok <- if (is.null(pairs)) logical(0) else as.numeric(triad_raw$age_at_tau[pairs$mk]) >= AGE_MIN & !is.na(triad_raw$age_at_tau[pairs$mk])
  fl <- data.frame(variant = tag,
                   step = c("Participants with >= 1 MK-6240 and >= 1 flortaucipir scan (not FAIL)",
                            paste0("Closest pair within ", H2H_MAX_GAP_DAYS, " days"), paste0("Age at MK-6240 scan >= ", AGE_MIN)),
                   n = sup_n(c(length(ids), sum(in_win), sum(age_ok))))
  logt(fl)
  if (is.null(pairs) || sum(age_ok) == 0) return(fl)
  pairs <- pairs[age_ok, ]
  logt(t(num_summary(pairs$gap)), "FTP minus MK scan gap (days)")
  h2h <- list(mk = add_groups(build_triad(triad_raw, pairs$mk, ""), "TRIAD"),
              mk_blur = add_groups(build_triad(triad_raw, pairs$mk, "_blur"), "TRIAD"),
              av = add_groups(build_triad(triad_raw, pairs$av, ""), "TRIAD"),          # unsmoothed (same HRRT as MK-6240)
              av_blur = add_groups(build_triad(triad_raw, pairs$av, "_blur"), "TRIAD"), gap = pairs$gap)
  check(identical(h2h$mk$id, h2h$av$id) && !anyDuplicated(h2h$mk$id), paste0("Head-to-head [", tag, "]: one aligned MK/FTP pair per participant"))
  logt(cat_table(paste("MK", h2h$mk$site, "/ FTP", h2h$av$site), "pair sites"), "Head-to-head pairs by site")
  saveRDS(h2h, file.path(DIR_DERIVED, paste0("h2h_pairs_", tag, ".rds")))
  fl
}
h2h_flow <- rbind(make_pairs(TRIAD_MAIN_SITES, TRIAD_FTP_SITES, "main"),
                  make_pairs(H2H_MERGED_SITES, H2H_MERGED_SITES, "MNI_CONC"))
save_tab(h2h_flow, "01_TRIAD_h2h_flow")

# =============================================================================
# Longitudinal datasets: all usable scans of the main-set participants (same tracer, same site rules)
# =============================================================================
hdr("Longitudinal datasets")
build_long <- function(nm, raw, builder) {
  s <- SETS[[nm]]; base <- datasets[[nm]]
  ok <- as_lgl(raw$include_main) %in% TRUE & raw$tau_tracer %in% s$tracer
  if (!is.null(s$site) && !is.null(raw$site_label)) ok <- ok & raw$site_label %in% s$site
  dts <- as.Date(raw$tau_date)
  is_base <- ok & as_lgl(raw[[s$base]]) %in% TRUE & raw[[ID_COL]] %in% base$id
  if (DATA_MODE == "synthetic" && !any(duplicated(raw[[ID_COL]][ok & raw[[ID_COL]] %in% base$id]))) {
    # Synthetic IDs are unique: create pseudo follow-ups ONLY to exercise the code.
    logp("  SYNTHETIC MODE: creating pseudo follow-up scans for ", nm)
    fu <- which(ok & !is_base); bi <- which(is_base); k <- min(length(fu), length(bi))
    set.seed(1); pick <- sample(bi, k)
    raw[[ID_COL]][fu[seq_len(k)]] <- raw[[ID_COL]][pick]
    dts[fu[seq_len(k)]] <- dts[pick] + round(runif(k, 300, 1500))
  }
  bdate <- tapply(dts[is_base], raw[[ID_COL]][is_base], min)
  idx <- which(ok & raw[[ID_COL]] %in% base$id)
  t_yr <- as.numeric(dts[idx] - as.Date(bdate[as.character(raw[[ID_COL]][idx])], origin = "1970-01-01")) / 365.25
  idx <- idx[!is.na(t_yr) & t_yr >= 0]; t_yr <- t_yr[!is.na(t_yr) & t_yr >= 0]
  L <- builder(raw, idx, s$sfx)
  L$years <- t_yr
  L <- L[order(L$id, L$years), ]
  # baseline covariates carried to every row
  m <- match(L$id, base$id)
  L$age_bl <- base$age[m]; L$sex <- base$sex[m]; L$educ <- base$educ[m]; L$dx_group_bl <- base$dx_group[m]; L$cl24_bl <- base$cl24[m]
  nfu <- tapply(L$years, L$id, function(v) sum(v > 0))
  logp("  ", nm, ": participants = ", sup_n(length(unique(L$id))), " | with >= 1 follow-up scan = ", sup_n(sum(nfu > 0)),
       " | scans = ", sup_n(nrow(L)), " | max follow-up (years), median among those followed = ",
       round(median(tapply(L$years, L$id, max)[nfu > 0]), 2))
  saveRDS(L, derived_path("long", nm))
}
build_long("TRIAD_MK_main", triad_raw, build_triad)
build_long("ADNI_main", adni_raw, build_adni)

saveRDS(datasets, file.path(DIR_DERIVED, "datasets.rds"))
logp("\nSaved derived/datasets.rds with sets: ", paste(names(datasets), collapse = ", "))
end_log()
