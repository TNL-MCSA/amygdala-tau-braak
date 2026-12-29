# =============================================================================
# 22_incremental_fit.R — does any region explain clinical variance that the others do not?
#   For each outcome (same tests and samples as the forest plot), cohort and region family (INC_FAMILIES):
#     covariates only:            y ~ age + sex + education                        -> R2_cov
#     all regions of the family:  y ~ covariates + regions                         -> R2_all
#     each region dropped in turn                                                  -> R2_without_r
#   Unique variance of region r = R2_all - R2_without_r (F-test, 1 df; BH-FDR within cohort x family)
#   Shared tau variance        = (R2_all - R2_cov) - sum of the unique parts
#   Participant bootstrap (N_BOOT_BETA): 95% CI of each unique part, and of amygdala-unique minus each
#   other region's unique part (paired). Unique R2 >= 0 by construction: inference rests on the F-test
#   and the paired differences. Families: main (amygdala, CA1, perirhinal); mtl (transentorhinal,
#   entorhinal, CA1, amygdala, perirhinal, parahippocampal); amygdala_subregions (basal, lateral,
#   centro-medial). No hippocampal subfield other than CA1 is available in the tables.
# =============================================================================
source("R/00_config.R"); source("R/functions.R")
start_log("22_incremental_fit")
datasets <- readRDS(file.path(DIR_DERIVED, "datasets.rds"))
tests <- readRDS(file.path(DIR_DERIVED, "tests.rds"))
COHORT_LABEL <- c(TRIAD_MK_main = "TRIAD", ADNI_main = "ADNI")
FAM_TITLE <- c(main = "Amygdala, CA1, perirhinal", mtl = "Six medial temporal regions", amygdala_subregions = "Amygdala subregions")
FAM_FIG <- c(main = "Figure4C_shared_vs_unique_variance", mtl = "FigureS24_shared_vs_unique_variance_MTL",
             amygdala_subregions = "FigureS25_shared_vs_unique_variance_amygdala_subregions")

# ---- ROI checks ------------------------------------------------------------------------------------
#   (1) whole amygdala (suvr_amyg_bilat) vs the voxel-weighted mean of its three subregions;
#   (2) eroded amygdala (suvr_b3_amyg, used everywhere) vs whole amygdala;
#   (3) eroded amygdala vs the amygdala implied by the Braak II + amygdala ROI: (V_b2+amyg x B2amyg - V_b2 x B2) / V_amyg_eroded,
#       assuming nested masks (V_b2+amyg = 1659 + 803). Agreement confirms both come from the same eroded mask.
hdr("ROI checks: whole vs subregions, eroded vs whole, eroded vs implied by the Braak II + amygdala ROI")
wv <- sapply(SUBREGION_VOXELS, sum)
cmp <- function(a, b) { ok <- is.finite(a) & is.finite(b); a <- a[ok]; b <- b[ok]
  c(n = sum(ok), mean_a = mean(a), mean_b = mean(b), mean_ratio_a_to_b = mean(a / b), sd_ratio = sd(a / b),
    pearson_r = cor(a, b), slope_a_on_b = unname(coef(lm(a ~ b))[2])) }
roi_chk <- do.call(rbind, lapply(names(COHORT_LABEL), function(nm) {
  d <- as.data.frame(datasets[[nm]]); out <- list()
  if (all(c("amyg_whole", names(wv)) %in% names(d)))
    out$w <- c(comparison = "whole (a) vs subregion composite (b)", cmp(d$amyg_whole, as.vector(as.matrix(d[, names(wv)]) %*% wv) / sum(wv)))
  if (all(c("amyg", "amyg_whole") %in% names(d))) out$e <- c(comparison = "eroded (a) vs whole (b)", cmp(d$amyg, d$amyg_whole))
  if (all(c("amyg", "braak2_amyg", "braak2") %in% names(d)))
    out$i <- c(comparison = "eroded (a) vs implied by Braak II + amygdala (b)",
               cmp(d$amyg, ((VOX_BRAAK2 + VOX_AMYG_ERODED) * d$braak2_amyg - VOX_BRAAK2 * d$braak2) / VOX_AMYG_ERODED))
  if (!length(out)) return(NULL)
  x <- as.data.frame(do.call(rbind, out), stringsAsFactors = FALSE); x$cohort <- COHORT_LABEL[[nm]]
  for (k in setdiff(names(x), c("comparison", "cohort"))) x[[k]] <- as.numeric(x[[k]])
  x$n <- sup_n(x$n); x[, c("cohort", setdiff(names(x), "cohort"))] }))
if (!is.null(roi_chk)) { logt(roi_chk); save_tab(roi_chk, "R_roi_check_amygdala") }

ALL <- list()
for (fam in names(INC_FAMILIES)) for (nm in names(COHORT_LABEL)) {
  RG <- INC_FAMILIES[[fam]]
  d <- as.data.frame(datasets[[nm]]); tt <- tests[[attr(datasets[[nm]], "meta")$cohort]]; tt <- tt[tt$col %in% names(d), ]
  d <- d[d$dx_group %in% ASSOC_GROUPS, ]   # CU + CI A+ (as the betas in 05)
  if (!all(RG %in% names(d))) { logp("Family ", fam, ": regions missing in ", nm, " (", paste(setdiff(RG, names(d)), collapse = ", "), ") - skipped"); next }
  hdr("Incremental fit (shared vs unique variance):", nm, "| family:", fam)
  res <- inc_fit(d, tt, RG, seed_offset = match(fam, names(INC_FAMILIES)) * 1000,
                 ref = if (fam == "amygdala_subregions") "amyg" else NULL)   # eroded amygdala (Braak mask), as everywhere
  if (is.null(res)) next
  res$set <- nm; res$cohort <- COHORT_LABEL[[nm]]; res$family <- fam
  inc_log(res)
  out <- res; out$n <- sup_n(out$n); save_tab(out, paste0("R_incremental_fit_", fam, "_", nm)); ALL[[paste(fam, nm)]] <- res
}
for (fam in names(INC_FAMILIES)) {
  A <- do.call(rbind, ALL[grepl(paste0("^", fam, " "), names(ALL))])
  if (is.null(A)) next
  tb <- do.call(rbind, tests[c("TRIAD", "ADNI")])     # same test order as the forest plots: behaviour first, then the rest
  p <- inc_plot(A, INC_FAMILIES[[fam]], unique(c(tb$label[tb$domain == "Behaviour"], tb$label[tb$domain != "Behaviour"])))
  save_fig(p, FAM_FIG[[fam]], 5.8, 6.2,
           legend = paste0(FAM_TITLE[[fam]], ": variance in each outcome explained by tau beyond age, sex and education (R2), split into the part shared",
                           " by all regions of the set (grey) and the part unique to each region (colours): the drop in R2 when that region is removed",
                           " from a model containing all of them. Dot: unique part significant (F-test, BH-FDR < 0.05). Negative unique or shared parts",
                           " (suppression) are drawn as 0; exact values and bootstrap CIs in R_incremental_fit_", fam, "_<cohort>.csv.",
                           if (fam == "amygdala_subregions") " Black tick: R2 explained by the amygdala (Braak-mask ROI) alone in the same participants." else ""))
}
end_log()
