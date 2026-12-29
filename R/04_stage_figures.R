# =============================================================================
# 04_stage_figures.R — Section C: amygdala, CA1 and perirhinal across Braak stages
#   z-scores vs stage 0, stage comparisons, crossing positivity, Figure 1
#   + the same under the alternative staging (F1)
# =============================================================================
source("R/00_config.R"); source("R/functions.R")
start_log("04_stage_figures")
COHORT_LABEL <- c(TRIAD_MK_main = "TRIAD ([\u00b9\u2078F]MK-6240)", ADNI_main = "ADNI ([\u00b9\u2078F]flortaucipir)")

fd_std <- list(); fd_alt <- list(); fd_sub <- list(); amyg_change <- list()
for (nm in names(COHORT_LABEL)) {
  d <- readRDS(derived_path("staged", nm)); thr <- readRDS(derived_path("thresholds", nm))
  ds <- run_C(nm, d, thr, "stage")
  da <- run_C(nm, d, thr, "stage_alt")
  if (!is.null(ds)) { fd_std[[nm]] <- fig1_data(ds, COHORT_LABEL[nm], "stage"); saveRDS(ds, derived_path("zscored", nm))
                      fd_sub[[nm]] <- fig1_data(ds, COHORT_LABEL[nm], "stage", c("amyg", SUB_REGIONS)) }
  if (!is.null(da)) fd_alt[[nm]] <- fig1_data(da, COHORT_LABEL[nm], "stage_alt")
  # How the amygdala-by-stage results change under the alternative staging
  if (!is.null(ds) && !is.null(da)) {
    pick <- function(x, lab) { a <- attr(x, "stage_comparisons"); a <- a[a$region == "Amygdala", ]
      data.frame(staging = lab, comparison = a$comparison, n_lower = a$n_lower, n_higher = a$n_higher,
                 adj_diff = a$adj_diff, p_lm = a$p_lm, p_welch = a$p_welch) }
    cr <- function(x, lab) { a <- attr(x, "crossing"); a <- a[a$region == "Amygdala", ]
      data.frame(staging = lab, crossing_stage = a$crossing_stage) }
    ch <- merge(rbind(pick(ds, "standard"), pick(da, "alternative")), rbind(cr(ds, "standard"), cr(da, "alternative")), by = "staging")
    ch$set <- nm; amyg_change[[nm]] <- ch
  }
}
if (length(amyg_change)) {
  ac <- do.call(rbind, amyg_change); logt(ac, "Amygdala results: standard vs alternative staging"); save_tab(ac, "C_amygdala_standard_vs_alternative_staging")
}
cap_mbi <- ""   # 2026-12-29: MBI colouring dropped
if (length(fd_std)) {
  p1 <- plot_fig1(fd_std, cap_mbi); save_fig(p1, "Figure1_regions_by_braak_stage", 9, 6.5, legend = FIG1_LEGEND)
  cc <- data.frame(set = names(fd_std), n_other_unclassified_grey = sapply(fd_std, function(f) sup_n(f$n_other)))
  save_tab(cc, "C_figure1_caption_counts")
  save_fig(plot_fig1(fd_sub, cap_mbi), "FigureS_amygdala_subregions_by_braak_stage", 12, 6.5)
}
if (length(fd_alt)) save_fig(plot_fig1(fd_alt, "Alternative staging (amygdala in Braak II)."),
                             "FigureS_regions_by_braak_stage_alternative_staging", 9, 6.5)
end_log()
