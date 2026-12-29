# =============================================================================
# 27_publication_tables.R — assembles the publication tables from existing outputs (no reanalysis)
#   Table 1  Participants (TRIAD and ADNI side by side)
#   Table S1 Regional thresholds, positivity by Braak stage and event-based model position
#   Table S2 Standard vs alternative staging: stage changes, precision, clinical validity
#   Table S3 Cross-sectional clinical associations: beta and unique R2
#   (Tables S4-S6 — AUC and longitudinal — dropped 2026-12-29)
# Writes output/publication_tables/Table_*.csv and Publication_tables.xlsx (if openxlsx or writexl is installed).
# Run after the main pipeline:  Rscript run_all.R 27
# =============================================================================
source("R/00_config.R"); source("R/functions.R")
start_log("27_publication_tables")
OUTP <- file.path(DIR_OUT, "publication_tables"); dir.create(OUTP, showWarnings = FALSE, recursive = TRUE)
SETS <- c(TRIAD = "TRIAD_MK_main", ADNI = "ADNI_main")
rd <- function(nm) { f <- file.path(DIR_TABLES, paste0(nm, ".csv"))
  if (!file.exists(f)) { logp("  missing source table: ", nm); return(NULL) }
  as.data.frame(fread(f, colClasses = "character")) }
num <- function(x) suppressWarnings(as.numeric(x))
f2 <- function(x, d = 2) ifelse(is.na(num(x)), "—", formatC(num(x), format = "f", digits = d))
ci <- function(e, lo, hi, d = 2) ifelse(is.na(num(e)), "—", paste0(f2(e, d), " [", f2(lo, d), ", ", f2(hi, d), "]"))
fp <- function(p) { p <- num(p); ifelse(is.na(p), "—", ifelse(p < 0.001, "<0.001", formatC(p, format = "f", digits = 3))) }
pct <- function(x) ifelse(is.na(num(x)), "—", paste0(formatC(100 * num(x), format = "f", digits = 0), "%"))
TABS <- list()
keep <- function(name, df, title) { df[is.na(df)] <- "—"; TABS[[name]] <<- list(df = df, title = title)
  fwrite(df, file.path(OUTP, paste0(name, ".csv"))); logt(head(df, 40), paste(name, "—", title)) }
REG <- c(ca1 = "CA1", amyg = "Amygdala", bl = "Basal", lat = "Lateral", nuc = "Centro-medial", prc = "Perirhinal",
         braak1 = "Transentorhinal (Braak I)", braak2 = "Braak II ROI", braak3 = "Braak III ROI",
         braak4 = "Braak IV", braak5 = "Braak V", braak6 = "Braak VI")

# ---- Table 1 ---------------------------------------------------------------------------------
T1_ROWS <- list(                     # label in the table = regex for the row in G_table1_<set>
  "n" = "^n$", "Age, years, mean (SD)" = "^Age", "Female, n (%)" = "^Female", "Education, years, mean (SD)" = "^Education",
  "Clinical diagnosis: AD spectrum, n (%)" = "^Clinical diagnosis AD spectrum", "Clinical diagnosis: non-AD, n (%)" = "^Clinical diagnosis non-AD",
  "Clinical diagnosis: MCI, n (%)" = "^MCI,", "Clinical diagnosis: dementia, n (%)" = "^Dementia,",
  "Not classifiable as CU / CI A+ / CI A−, n" = "^Not in CU",
  "Amyloid positive (centiloid ≥ 24), n (%)" = "^Amyloid positive \\(centiloid", "Centiloid, median [IQR]" = "^Centiloid, median",
  "APOE ε4 carrier, n (%)" = "^APOE e4 carrier", "MMSE, median [IQR]" = "^MMSE", "CDR-SB, median [IQR]" = "^CDR-SB",
  "Braak stage 0, n (%)" = "^Braak group 0,", "Braak stage I–II, n (%)" = "^Braak group I-II", "Braak stage III–IV, n (%)" = "^Braak group III-IV",
  "Braak stage V–VI, n (%)" = "^Braak group V-VI", "Discordant pattern, n (%)" = "^Braak group discordant",
  "ADNI phase 2 / 3 / 4, n" = "^Phase ADNI")
t1 <- lapply(names(SETS), function(co) { g <- rd(paste0("G_table1_", SETS[[co]])); if (is.null(g)) return(NULL)
  out <- do.call(rbind, lapply(names(T1_ROWS), function(lab) { r <- g[grepl(T1_ROWS[[lab]], g$variable), -1, drop = FALSE]
    if (!nrow(r)) return(setNames(as.data.frame(as.list(rep("—", ncol(g) - 1)), check.names = FALSE), names(g)[-1]))
    if (nrow(r) > 1) r <- as.data.frame(lapply(r, function(v) paste(sub(" \\(.*", "", v), collapse = " / ")), check.names = FALSE)
    r[1, , drop = FALSE] }))
  names(out) <- paste(co, names(out)); out })
if (all(!vapply(t1, is.null, TRUE))) {
  T1 <- data.frame(Characteristic = names(T1_ROWS), t1[[1]], t1[[2]], check.names = FALSE)
  T1 <- T1[!apply(T1[, -1], 1, function(v) all(v %in% c("—", "0", "0 (0.0%)"))), ]
  keep("Table_1", T1, "Participant characteristics at the baseline tau-PET scan")
}

# ---- Table S1: regional timing ---------------------------------------------------------------
s1 <- lapply(names(SETS), function(co) { st <- SETS[[co]]
  th <- rd(paste0("A_thresholds_", st)); pos <- rd(paste0("C_positivity_by_stage_", st))
  cr <- rd(paste0("C_crossing_summary_", st))
  eb <- rd(paste0("P_ebm_lingual_sequence_", st)) %||% rd(paste0("P_ebm_sequence_", st))   # main figure = EBM with lingual
  regs <- unique(c(c("Transentorhinal (Braak I)", "Entorhinal", "CA1", "Amygdala", "Basal", "Lateral", "Centro-medial",
                     "Perirhinal", "Parahippocampal", "Fusiform", "Braak IV", "Braak V", "Lingual", "Braak VI")))
  if (!is.null(eb)) regs <- unique(c(regs, eb$event))
  do.call(rbind, lapply(regs, function(r) {
    code <- names(REG)[REG == r]
    thr <- if (!is.null(th) && length(code) && any(th$roi == code)) { x <- th[th$roi == code, ][1, ]; ci(x$threshold, x$ci_lo, x$ci_hi) } else "—"
    pp <- vapply(1:3, function(s) { if (is.null(pos)) return("—"); x <- pos[pos$region == r & pos$stage == s, ]
      if (!nrow(x)) return("—"); if (is.na(num(x$n)) || num(x$n) < SMALL_CELL) return(paste0(x$n_pos, "/", x$n))
      if (x$n_pos == "<5") return(paste0("<5/", x$n)); paste0(pct(x$prop_pos), " (", x$n_pos, "/", x$n, ")") }, "")
    crs <- if (!is.null(cr) && any(cr$region == r)) { v <- cr$crossing_stage[cr$region == r][1]
      if (v %in% c("none", "")) "not crossed" else if (!is.na(num(v))) as.character(as.roman(num(v))) else v } else "—"
    ebp <- if (!is.null(eb) && any(eb$event == r)) { x <- eb[eb$event == r, ][1, ]
      paste0(x$ml_position, " [", f2(x$`boot_pos_2.5`, 0), "–", f2(x$`boot_pos_97.5`, 0), "]") } else "—"
    data.frame(Cohort = co, Region = r, `Threshold, SUVR [95% CI]` = thr, `Positive at Braak I` = pp[1],
               `Positive at Braak II` = pp[2], `Positive at Braak III` = pp[3],
               `EBM position [bootstrap 95% range]` = ebp, check.names = FALSE) })) })
S1 <- do.call(rbind, s1)
if (!is.null(S1)) { S1 <- S1[!apply(S1[, 3:7], 1, function(v) all(v == "—")), ]
  keep("Table_S1", S1, "Regional positivity thresholds, positivity by Braak stage and event-based model position") }

# ---- Table S2: standard vs alternative staging ------------------------------------------------
s2 <- list()
add2 <- function(sec, meas, tri, adn) s2[[length(s2) + 1]] <<- data.frame(Section = sec, Measure = meas, TRIAD = tri, ADNI = adn, check.names = FALSE)
rc <- lapply(SETS, function(st) rd(paste0("B_reclassification_", st)))
if (!any(vapply(rc, is.null, TRUE))) {
  g <- function(co, v) rc[[co]][[v]][1]
  add2("A. Stage changes", "Participants staged under both, n", g("TRIAD", "n_staged_both"), g("ADNI", "n_staged_both"))
  add2("A. Stage changes", "Changed stage, n (%)", paste0(g("TRIAD", "changed"), " (", g("TRIAD", "pct_changed"), "%)"), paste0(g("ADNI", "changed"), " (", g("ADNI", "pct_changed"), "%)"))
  V <- c(higher_in_alt = "Higher stage under alternative, n", lower_in_alt = "Lower stage under alternative, n",
         ordinal_to_discordant = "Ordinal → discordant, n", discordant_to_ordinal = "Discordant → ordinal, n")
  for (v in names(V)) add2("A. Stage changes", V[[v]], g("TRIAD", v), g("ADNI", v))
}
q <- NULL   # 2026-12-10: precision comparisons dropped from the paper (Q_precision_summary still written by 19)
if (!is.null(q)) {
  q <- q[!grepl("MK-6240 blurred|blur$|MK_blur", q$set) & !(grepl("Cross-tracer", q$analysis) & (q$metric != "Spearman rho" | !grepl("all pairs", q$analysis))), ]   # main: unsmoothed h2h
  for (k in unique(paste(q$analysis, q$metric, q$comparison, sep = " | "))) {
    x <- q[paste(q$analysis, q$metric, q$comparison, sep = " | ") == k, ]
    val <- function(pat) { y <- x[grepl(pat, x$set), ]; if (!nrow(y)) "—" else ci(y$estimate[1], y$ci_lo[1], y$ci_hi[1]) }
    lab <- paste0(
      c("ICC" = "Within-person ICC, CU A− repeat scans", "Within-person CV (%)" = "Within-person CV (%), CU A− repeat scans",
        "Spearman rho" = "Cross-tracer Spearman ρ, head-to-head", "Stage changes (% of resamples)" = "Stage changes across threshold bootstrap, % (stages 0–III)")[x$metric[1]],
      ifelse(grepl("Braak II \\+", x$comparison[1]), ": Braak II ROI", ifelse(grepl("Braak III without", x$comparison[1]), ": Braak III ROI", "")))
    add2("B. Precision (alternative minus standard)", ifelse(is.na(lab), k, lab), val("TRIAD"), val("ADNI"))
  }
}
hk <- NULL  # 2026-12-10: head-to-head kappa dropped from the paper
if (!is.null(hk)) { x <- hk[grepl("unblurred", hk$mk_images) & grepl("kappa", hk$metric), ]
  if (nrow(x)) add2("B. Precision (alternative minus standard)", "Head-to-head MK-6240 vs flortaucipir stage agreement (both unsmoothed), weighted κ",
                    ci(x$alt_minus_standard[1], x$ci_lo[1], x$ci_hi[1]), "—") }
tr <- rd("N_stage_W_trend")
if (!is.null(tr)) {
  short <- function(m) sub(",.*| \\(TRIAD:.*", "", m)
  tr$short <- short(tr$measure)
  for (m in unique(tr$short)) { val <- function(co) { y <- tr[tr$short == m & tr$set == SETS[[co]], ]
      if (!nrow(y)) "—" else paste0(f2(y$rho_std), " → ", f2(y$rho_alt), "; Δ ", ci(y$alt_minus_std, y$ci_lo, y$ci_hi, 3)) }
    add2("B. Clinical validity: Spearman ρ, stage vs W-score (standard → alternative; difference [95% CI])", m, val("TRIAD"), val("ADNI")) }
}
if (length(s2)) keep("Table_S2", do.call(rbind, s2), "Standard vs alternative staging (amygdala moved into Braak II)")

# ---- Table S3: cross-sectional associations ---------------------------------------------------
s3 <- lapply(names(SETS), function(co) { st <- SETS[[co]]
  a <- rd(paste0("D_associations_", st)); u <- rd(paste0("R_incremental_fit_main_", st)); if (is.null(a)) return(NULL)
  a <- a[a$family == "main", ]
  a <- a[order(!grepl("^Mem", a$domain), a$domain, a$test_label), ]
  out <- data.frame(Measure = a$test_label, Region = a$region_label, n = a$n, beta = ci(a$beta_std, a$ci_lo, a$ci_hi), p = fp(a$p_fdr))
  if (!is.null(u)) { u$key <- paste(u$test_label, u$region_label); uu <- u[match(paste(out$Measure, out$Region), u$key), ]
    out$ur2 <- ci(uu$unique_r2, uu$unique_lo, uu$unique_hi, 3); out$pu <- fp(uu$p_fdr) } else { out$ur2 <- "—"; out$pu <- "—" }
  names(out)[3:7] <- paste(co, c("n", "β [95% CI]", "p (FDR)", "unique R² [95% CI]", "p unique (FDR)")); out })
s3 <- Filter(Negate(is.null), s3)
if (length(s3)) { S3A <- Reduce(function(x, y) merge(x, y, by = c("Measure", "Region"), all = TRUE, sort = FALSE), s3)
  mo <- unique(unlist(lapply(s3, `[[`, "Measure")))
  S3A$Region <- factor(S3A$Region, c("CA1", "Amygdala", "Perirhinal")); S3A <- S3A[order(match(S3A$Measure, mo), S3A$Region), ]
  S3A$Region <- as.character(S3A$Region)
  keep("Table_S3", S3A, "Cross-sectional associations of regional tau-PET with clinical measures (standardised β adjusted for age, sex and education; unique R²)") }
# 2026-12-29: Table S4 (AUC) and Tables S5-S6 (longitudinal) dropped from the paper

# ---- Excel workbook ----------------------------------------------------------------------------
xl <- file.path(OUTP, "Publication_tables.xlsx")
if (requireNamespace("openxlsx", quietly = TRUE)) {
  wb <- openxlsx::createWorkbook()
  for (nm in names(TABS)) { openxlsx::addWorksheet(wb, nm)
    openxlsx::writeData(wb, nm, TABS[[nm]]$title, startRow = 1)
    openxlsx::writeData(wb, nm, TABS[[nm]]$df, startRow = 3, headerStyle = openxlsx::createStyle(textDecoration = "bold"))
    openxlsx::setColWidths(wb, nm, seq_len(ncol(TABS[[nm]]$df)), "auto") }
  openxlsx::saveWorkbook(wb, xl, overwrite = TRUE); logp("Saved ", xl)
} else if (requireNamespace("writexl", quietly = TRUE)) {
  writexl::write_xlsx(lapply(TABS, `[[`, "df"), xl); logp("Saved ", xl)
} else logp("No openxlsx/writexl: CSVs only (", OUTP, ")")
logp("Publication tables: ", paste(names(TABS), collapse = ", "))
end_log()
