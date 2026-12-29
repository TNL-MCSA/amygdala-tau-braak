# =============================================================================
# 25_figure_assembly.R — main Figure 5 from panels saved by other scripts (derived/panels/)
#   Figure 5 (associations):   A forest plot (05) | B shared vs unique, amygdala/CA1/perirhinal (22)
#                              | C shared vs unique among amygdala subregions (22)
#   Figure 6 (AUC, longitudinal decline) dropped 2026-12-29.
#   No refitting: rerun 05 and 22 first if their data changed.
# =============================================================================
source("R/00_config.R"); source("R/functions.R")
start_log("25_figure_assembly")
pan <- function(n) { f <- file.path(DIR_PANELS, paste0(n, ".rds")); if (file.exists(f)) readRDS(f) else { logp("Missing panel: ", n); NULL } }
we <- function(x) wrap_elements(full = x$p)
leg <- function(tags, xs) paste(unlist(Map(function(t, x) if (!is.null(x$legend)) paste0("(", t, ") ", x$legend), tags, xs)), collapse = " ")
tagth <- theme(plot.tag = element_text(face = "bold", size = 10))

f5 <- list(A = pan("Figure2_associations_forest"), B = pan("Figure4C_shared_vs_unique_variance"),
           C = pan("FigureS25_shared_vs_unique_variance_amygdala_subregions"))
if (all(!vapply(f5, is.null, TRUE))) {
  half <- function(x) { x$p <- x$p & guides(fill = guide_legend(nrow = 2, byrow = TRUE)) &
                          labs(x = "R\u00b2 beyond age, sex, education") &
                          theme(legend.text = element_text(size = 7), legend.box = "vertical", legend.spacing.y = unit(0.05, "cm")); x }
  f5$B <- half(f5$B); f5$C <- half(f5$C)
  fig <- we(f5$A) / (we(f5$B) | we(f5$C)) + plot_layout(heights = c(1.15, 1)) + plot_annotation(tag_levels = "A") & tagth
  save_fig(fig, "Figure5_regional_associations", 6.5, 9, legend = leg(c("A", "B", "C"), f5))
} else logp("Figure 5 not assembled (panel missing).")

end_log()
