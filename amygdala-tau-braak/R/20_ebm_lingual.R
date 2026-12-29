# =============================================================================
# 20_ebm_lingual.R — supplementary EBM with lingual added (after fusiform in the hypothesised order).
#   Tests independently, with a data-driven method, whether lingual belongs with the Braak III regions.
#   Same model as 17_event_based_model.R; outputs P_ebm_lingual_* and P_ebm_lingual_vs_main
#   (does adding lingual change the order of the other events?).
# =============================================================================
EBM_VARIANT <- "lingual"
source("R/17_event_based_model.R")
