# =============================================================================
# 10_braak_correlations.R — is amygdalar tau more correlated with Braak II than Braak III?
#   r(region, Braak II) vs r(region, Braak III) and vs r(region, Braak III without its
#   amygdala component), compared with the Meng-Rosenthal-Rubin test and a paired bootstrap.
#   CA1 (expected: closer to II) and perirhinal (expected: closer to III) as reference regions.
# =============================================================================
source("R/00_config.R"); source("R/functions.R")
start_log("10_braak_correlations")
datasets <- readRDS(file.path(DIR_DERIVED, "datasets.rds"))
all <- list()
for (nm in c("TRIAD_MK_main", "ADNI_main", "TRIAD_MK_blur", "TRIAD_AV_blur", "ADNI_MK", "ADNI_qcsens", "TRIAD_MK_qcsens"))
  all[[nm]] <- run_corr(nm, datasets[[nm]])
save_tab(do.call(rbind, all), "H_braak2_vs_braak3_correlation_all_sets")
end_log()
