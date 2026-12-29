# =============================================================================
# 24_site_pooling_check.R — should the main TRIAD MK-6240 set pool sites (blurred)?
#   What MNI + Concordia + VMED would add: participants per Braak stage, clinical data, threshold shifts,
#   and SUVR of Braak 0 A- participants by site (scanner offset vs composition). Aggregates only.
#   Needs derived/triad_allsites_blur.rds (01_prepare) and the TRIAD_MK_blur thresholds (02).
# =============================================================================
source("R/00_config.R"); source("R/functions.R")
start_log("24_site_pooling_check")
f_all <- file.path(DIR_DERIVED, "triad_allsites_blur.rds")
if (!file.exists(f_all)) { logp("No site information (", f_all, " not written by 01): site pooling check skipped."); end_log(); quit(save = "no", status = 0) }
d <- readRDS(f_all)
TESTS_TRIAD <- readRDS(file.path(DIR_DERIVED, "tests.rds"))$TRIAD
sites <- unname(TRIAD_SITE_MAP)
cnt <- function(x) sup_n(sum(x, na.rm = TRUE))

hdr("1. Thresholds: MNI only vs pooled sites (GMM, 200 bootstraps)")
rois <- c("ca1", "amyg", "prc", BRAAK_ROIS)
pools <- list(MNI = "MNI", `MNI+CONC` = c("MNI", "Concordia"), `MNI+VMED` = c("MNI", "VMED"), All = sites)
th <- do.call(rbind, lapply(names(pools), function(p) {
  x <- d[d$site %in% pools[[p]], ]
  f <- do.call(rbind, par_lapply(rois, function(r) fit_gmm_threshold(x[[r]], r, nboot = 200)))
  data.frame(pool = p, f[, c("roi", "n", "threshold", "ci_lo", "ci_hi")]) }))
ref <- th[th$pool == "MNI", c("roi", "threshold")]; names(ref)[2] <- "thr_MNI"
th <- merge(th, ref, by = "roi"); th$pct_vs_MNI <- round(100 * (th$threshold / th$thr_MNI - 1), 1)
th <- th[order(match(th$roi, rois), match(th$pool, names(pools))), ]
logt(th[, c("roi", "pool", "n", "threshold", "ci_lo", "ci_hi", "pct_vs_MNI")]); save_tab(th, "24_thresholds_by_pool")

# Staging thresholds: the main blurred set's (MNI); if absent, the MNI-only fit above
f_thr <- derived_path("thresholds", "TRIAD_MK_blur")
thr <- if (file.exists(f_thr)) readRDS(f_thr) else th[th$pool == "MNI", c("roi", "threshold")]
if (!all(BRAAK_ROIS %in% thr$roi)) thr <- th[th$pool == "MNI", c("roi", "threshold")]
logp("Staging thresholds: ", if (file.exists(f_thr)) "TRIAD_MK_blur (02/07)" else "MNI-only fit above")
d$stage <- stage_with(d, thr, BRAAK_ROIS)
d$sg <- with(d, ifelse(is.na(stage), "missing", ifelse(stage %in% c("4", "5", "6"), "IV-VI",
             ifelse(stage %in% c("DH", "DHS", "D"), "atypical", c("0" = "0", "1" = "I", "2" = "II", "3" = "III")[stage]))))

hdr("2. Participants by Braak stage (blurred, MNI blurred thresholds) and site")
lv <- c("0", "I", "II", "III", "IV-VI", "atypical", "missing")
tab <- do.call(rbind, lapply(c(sites, "All"), function(s) {
  x <- if (s == "All") d else d[d$site %in% s, ]
  data.frame(site = s, n = sup_n(nrow(x)), t(sapply(lv, function(l) cnt(x$sg == l))), check.names = FALSE) }))
logt(tab); save_tab(tab, "24_stage_by_site")

hdr("3. Clinical data by site (baseline visit)")
nt <- rowSums(!is.na(d[, intersect(TESTS_TRIAD$col, names(d)), drop = FALSE]))
cl <- do.call(rbind, lapply(sites, function(s) { i <- d$site %in% s
  data.frame(site = s, n = sup_n(sum(i)), CU = cnt(i & d$dx_group == "CU"), CI_Apos = cnt(i & d$dx_group == "CI A+"),
             centiloid = cnt(i & !is.na(d$cl)), memory_2plus_tests = cnt(i & nt >= MEM_MIN_TESTS[["TRIAD"]]),
             cdrsb = cnt(i & !is.na(d$cdrsb)), mbi_c = cnt(i & !is.na(d$mbi_score))) }))
logt(cl); save_tab(cl, "24_clinical_by_site")

hdr("4. Early-region positivity at Braak I-II by site")
key <- c("ca1", "amyg", "prc")
tk <- setNames(thr$threshold, thr$roi)[key]
pp <- do.call(rbind, lapply(c(sites, "All"), function(s) do.call(rbind, lapply(c("I", "II"), function(g) {
  x <- d[(s == "All" | d$site %in% s) & d$sg %in% g, ]
  data.frame(site = s, stage = g, n = sup_n(nrow(x)),
             t(sapply(key, function(r) if (nrow(x) < SMALL_CELL) "-" else n_pct(sum(x[[r]] > tk[[r]], na.rm = TRUE), nrow(x))))) }))))
logt(pp); save_tab(pp, "24_early_positivity_by_site")

hdr("5. Braak 0, amyloid-negative participants: median SUVR by site (offset check; n < 5 suppressed)")
neg <- d[d$sg %in% "0" & d$cl24 %in% 0, ]
off <- do.call(rbind, lapply(sites, function(s) { x <- neg[neg$site %in% s, ]
  data.frame(site = s, n = sup_n(nrow(x)), t(sapply(c("braak1", "braak2", "ca1", "amyg", "prc", "braak3", "braak6"),
    function(r) if (nrow(x) >= SMALL_CELL) round(median(x[[r]], na.rm = TRUE), 3) else NA))) }))
logt(off); save_tab(off, "24_reference_suvr_by_site")
end_log()
