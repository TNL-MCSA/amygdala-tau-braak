# Run the whole pipeline from the project folder:  Rscript run_all.R
# Run only some scripts (by number, pipeline order kept; KEY_RESULTS and ALL_LOGS always rebuilt):
#   Rscript run_all.R 15 22
# Memory-composite sensitivity (RAVLT A7 only; outputs in output/sensitivity_memA7/):
#   AMYG_MEM_VARIANT=A7 Rscript run_all.R 15 26
# Redraw the figures without re-running the EBM (needs output/ and derived/ from a previous full run):
#   Rscript run_all.R 04 05 11 15 18 21 25
#   Scripts that do not depend on each other run at the same time; cores are shared between them.
#   Console output of each script goes to output/logs/console_<script>.txt; this window shows progress only.
#   At the end: output/ALL_LOGS.txt (every log, in order) and output/KEY_RESULTS.txt (key tables).
source("R/00_config.R")
dir.create(DIR_LOGS, recursive = TRUE, showWarnings = FALSE)
STAGES <- list(
  "01_prepare",
  "02_gmm_thresholds",
  c("03_staging", "05_associations", "22_incremental_fit", "10_braak_correlations"),
  c("04_stage_figures", "08_table1"),
  "07_supplementary",
  c("11_gmm_checks", "12_classification_convergence", "14_threshold_methods", "15_staging_clinical_contrast", "17_event_based_model", "19_precision", "24_site_pooling_check"),
  "20_ebm_lingual",
  "21_figure_alt_staging",
  "26_memory_sensitivity",
  "28_roi_correlations",
  "27_publication_tables",
  c("18_figure_ebm", "25_figure_assembly"),
  "13_key_results")
ALL_STAGES <- STAGES
# Skip scripts by number, e.g. AMYG_SKIP=17,20 Rscript run_all.R  (the EBM is slow and only changes when the data change)
skip <- trimws(strsplit(Sys.getenv("AMYG_SKIP", ""), ",")[[1]]); skip <- sprintf("%02d", as.integer(skip[nzchar(skip)]))
if (length(skip)) {
  STAGES <- Filter(length, lapply(STAGES, function(st) st[!substr(st, 1, 2) %in% skip]))
  cat("Skipping:", paste(skip, collapse = ", "), "\n")
}
args <- commandArgs(trailingOnly = TRUE)
if (length(args)) {
  want <- unique(c(sprintf("%02d", as.integer(args)), if (MEM_VARIANT != "A7") "13"))
  STAGES <- Filter(length, lapply(STAGES, function(st) st[substr(st, 1, 2) %in% want]))
  miss <- setdiff(want, substr(unlist(STAGES), 1, 2))
  if (length(miss)) stop("Unknown script number(s): ", paste(miss, collapse = ", "))
  cat("Running only:", paste(unlist(STAGES), collapse = ", "), "\n")
}
total <- max(1, N_CORES); t0 <- Sys.time()
cat("Cores available to the pipeline:", total, "\n")
for (st in STAGES) {
  per <- max(1, total %/% length(st))
  res <- parallel::mclapply(st, function(s) {
    t1 <- Sys.time()
    out <- file.path(DIR_LOGS, paste0("console_", s, ".txt"))
    code <- system2("Rscript", file.path("R", paste0(s, ".R")), stdout = out, stderr = out,
                    env = paste0("AMYG_CORES=", per))
    c(script = s, code = code, min = round(as.numeric(difftime(Sys.time(), t1, units = "mins")), 1))
  }, mc.cores = length(st), mc.preschedule = FALSE)
  for (r in res) cat(sprintf("  %-24s %s  (%s min)\n", r["script"], if (r["code"] == "0") "OK" else "FAILED", r["min"]))
  bad <- Filter(function(r) r["code"] != "0", res)
  if (length(bad)) stop("Script failed: ", bad[[1]]["script"], " - see output/logs/console_", bad[[1]]["script"], ".txt")
}
writeLines(capture.output(sessionInfo()), file.path(DIR_LOGS, "sessionInfo.txt"))
# One file with every log, in pipeline order
ord <- unlist(ALL_STAGES)            # every existing log, so partial reruns keep the full file
logs <- file.path(DIR_LOGS, paste0(ord, ".log")); logs <- logs[file.exists(logs)]
writeLines(unlist(lapply(logs, readLines)), file.path(DIR_OUT, "ALL_LOGS.txt"))
cat(sprintf("\nAll scripts finished in %.1f min.\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
cat("Send back: output/KEY_RESULTS.txt (short) and output/ALL_LOGS.txt (everything), or the whole output/ folder.\n")
cat("Never send derived/.\n")
