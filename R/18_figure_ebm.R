# =============================================================================
# 18_figure_ebm.R — positional variance diagrams from the saved EBM tables (no refitting)
#   Rows: events in the hypothesised order (EBM_EVENTS), identical in every panel, so a swap
#   between cohorts appears off the diagonal. Columns: position in the sequence.
#   Fill and label: % of bootstrap resamples placing the event at that position (labels >= 5%).
#   Figure 3 (main): the EBM with lingual (20_ebm_lingual.R), TRIAD MK-6240 | ADNI flortaucipir.
#   The EBM without lingual and the blurred TRIAD EBM are kept as tables only (figures cut, see FIG_CUT).
# =============================================================================
source("R/00_config.R"); source("R/functions.R")
start_log("18_figure_ebm")
PANELS <- c(TRIAD_MK_main = "TRIAD [\u00b9\u2078F]MK-6240", ADNI_main = "ADNI [\u00b9\u2078F]flortaucipir",
            TRIAD_MK_blur = "TRIAD [\u00b9\u2078F]MK-6240 (6 mm)")

read_pv <- function(nm, pfx = "P_ebm_", events = EBM_EVENTS) {
  f <- file.path(DIR_TABLES, paste0(pfx, "positional_variance_", nm, ".csv"))
  if (!file.exists(f)) { logp("Not found: ", f); return(NULL) }
  x <- fread(f, header = TRUE, check.names = FALSE)
  pos <- setdiff(names(x), "event")
  long <- data.frame(event = rep(x$event, length(pos)), position = rep(as.integer(pos), each = nrow(x)),
                     pct = unlist(x[, pos, with = FALSE], use.names = FALSE))
  ord <- unname(events[events %in% long$event])
  long$event <- factor(long$event, levels = rev(ord))
  long$panel <- PANELS[nm]
  long
}
pv_plot <- function(x, show_y = TRUE) {
  N <- max(x$position)
  ggplot(x, aes(position, event, fill = pct)) +
    geom_tile(colour = "grey93", linewidth = 0.15) +
    geom_text(aes(label = ifelse(pct >= 5, sprintf("%.0f", pct), ""), colour = pct >= 60), size = 2.1, show.legend = FALSE) +
    scale_colour_manual(values = c(`FALSE` = "black", `TRUE` = "white")) +
    scale_fill_gradient(low = "white", high = "#1F3B6E", limits = c(0, 100), name = "Bootstrap\nresamples (%)",
                        guide = guide_colourbar(title.position = "top", ticks = FALSE)) +
    scale_x_continuous(breaks = seq_len(N), expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
    labs(title = unique(x$panel), x = "Position in the event sequence", y = NULL) +
    coord_fixed() + theme_pub(8) +
    theme(panel.grid = element_blank(), plot.title = element_text(size = 8.5, face = "bold"),
          axis.text.y = if (show_y) element_text(size = 7.5) else element_blank(), legend.position = "right",
          legend.title = element_text(size = 7, face = "plain"), legend.text = element_text(size = 6.5),
          legend.key.height = unit(1.1, "cm"), legend.key.width = unit(0.25, "cm"))
}
L <- lapply(names(PANELS), read_pv); names(L) <- names(PANELS)
if (!is.null(L$TRIAD_MK_main) && !is.null(L$ADNI_main)) {
  p <- pv_plot(L$TRIAD_MK_main) + pv_plot(L$ADNI_main, show_y = FALSE) + plot_layout(guides = "collect") &
       theme(legend.position = "right")
  save_fig(p, "Figure2_EBM_positional_variance", 6.5, 3.6,
           legend = paste("Positional variance diagrams of the event-based model. Rows: regional tau abnormality events in the hypothesised order;",
                          "columns: position in the sequence. Shading and numbers: % of 1,000 bootstrap resamples placing the event at that position",
                          "(white = 0%, dark blue = 100%; values < 5% not printed). Off-diagonal cells indicate departures from the hypothesised order."))
}
if (!is.null(L$TRIAD_MK_blur)) save_fig(pv_plot(L$TRIAD_MK_blur), "S_EBM_positional_variance_TRIAD_blur", 4, 3.8)
# main figure: EBM with lingual (20_ebm_lingual.R)
EV_LING_FIG <- append(EBM_EVENTS, c(ling = "Lingual"), after = which(names(EBM_EVENTS) == "braak5"))   # row order: lingual after Braak V
LL <- lapply(c("TRIAD_MK_main", "ADNI_main"), read_pv, pfx = "P_ebm_lingual_", events = EV_LING_FIG)
if (!any(vapply(LL, is.null, TRUE))) {
  p <- pv_plot(LL[[1]]) + pv_plot(LL[[2]], show_y = FALSE) + plot_layout(guides = "collect") & theme(legend.position = "right")
  save_fig(p, "FigureS_EBM_with_lingual", 6.5, 2.9,
           legend = paste("Positional variance diagrams of the event-based model, candidate Braak III regions including the lingual gyrus.",
                          "Rows: regional tau abnormality events in the hypothesised order (lingual placed after Braak V, where the model puts it);",
                          "columns: position in the sequence. Shading and numbers: % of 1,000 bootstrap resamples placing the event at that position",
                          "(white = 0%, dark blue = 100%; values < 5% not printed). Off-diagonal cells indicate departures from the hypothesised order."))
}
end_log()
