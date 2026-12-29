# =============================================================================
# 02_gmm_thresholds.R — Section A: Gaussian-mixture positivity thresholds (main sets)
# =============================================================================
source("R/00_config.R"); source("R/functions.R")
start_log("02_gmm_thresholds")
datasets <- readRDS(file.path(DIR_DERIVED, "datasets.rds"))
logp("Bootstrap resamples: ", N_BOOT_GMM, " | model: Mclust(G = 2, modelNames = 'V') | threshold: equal weighted densities between the means")

all_thr <- list()
for (nm in c("TRIAD_MK_main", "ADNI_main")) all_thr[[nm]] <- run_A(nm, datasets[[nm]])
thr <- do.call(rbind, all_thr)
save_tab(thr, "A_thresholds_main_SUVR")
logp("\nz-score versions of the thresholds are in C_zscore_reference_<set>.csv (they need the stage-0 group from 03).")
end_log()
