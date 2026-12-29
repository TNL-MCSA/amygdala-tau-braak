# =============================================================================
# 03_staging.R — Section B: Braak staging with each cohort's own GMM thresholds
#   standard (braak2, braak3) and alternative (braak2_amyg, braak3_noamyg) staging
#   + heatmap standard (columns) vs alternative (rows)
# =============================================================================
source("R/00_config.R"); source("R/functions.R")
start_log("03_staging")
datasets <- readRDS(file.path(DIR_DERIVED, "datasets.rds"))
hm <- list()
for (nm in c("TRIAD_MK_main", "ADNI_main")) {
  thr <- readRDS(derived_path("thresholds", nm))
  d <- run_B(nm, datasets[[nm]], thr)
  saveRDS(d, derived_path("staged", nm))
  hm[[nm]] <- plot_stage_heatmap(d$stage, d$stage_alt, "Standard staging (amygdala in Braak III)",
                                 "Alternative staging (amygdala in Braak II)", sub("_.*", "", nm))
}
save_fig(hm[[1]] + hm[[2]] + plot_layout(guides = "collect") + plot_annotation(tag_levels = "A"),
         "FigureS_heatmap_standard_vs_alternative_staging", 12, 5.5)
end_log()
