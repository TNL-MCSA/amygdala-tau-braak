# =============================================================================
# 00_config.R — the ONLY file to edit when switching synthetic <-> real data.
# =============================================================================

# ---- Data mode ---------------------------------------------------------------
# "synthetic": test files; duplicate participants are de-duplicated with a warning.
# "real":      the final tables; any failed integrity check stops the run.
DATA_MODE <- "synthetic"

# ---- Input paths (read-only) -------------------------------------------------
if (DATA_MODE == "real") {
  PATH_ADNI  <- "path/to/ADNI_table.csv"     # set to your local ADNI table
  PATH_TRIAD <- "path/to/TRIAD_table.csv"    # set to your local TRIAD table
} else {
  PATH_ADNI  <- "data_synthetic/synthetic_ADNI.csv"
  PATH_TRIAD <- "data_synthetic/synthetic_TRIAD.csv"
}

# ---- Output locations ----------------------------------------------------------
# output/  = aggregate results only (safe to send back).
# derived/ = participant-level intermediate files (stay on the server; never send).
DIR_OUT     <- "output"
DIR_TABLES  <- file.path(DIR_OUT, "tables")
DIR_FIGS    <- file.path(DIR_OUT, "figures")
DIR_LOGS    <- file.path(DIR_OUT, "logs")
DIR_DERIVED <- "derived"
DIR_PANELS  <- file.path(DIR_DERIVED, "panels")
# Memory-composite sensitivity run (RAVLT = A7 only):  AMYG_MEM_VARIANT=A7 Rscript run_all.R 15 26
#   writes to output/sensitivity_memA7/ and derived/panels_memA7/ so the main results are untouched.
MEM_VARIANT <- toupper(Sys.getenv("AMYG_MEM_VARIANT", ""))
if (MEM_VARIANT == "A7") {
  DIR_OUT    <- file.path("output", "sensitivity_memA7")
  DIR_TABLES <- file.path(DIR_OUT, "tables"); DIR_FIGS <- file.path(DIR_OUT, "figures"); DIR_LOGS <- file.path(DIR_OUT, "logs")
  DIR_PANELS <- file.path(DIR_DERIVED, "panels_memA7")
}

# ---- Identifier column ---------------------------------------------------------
ID_COL <- "ptid"

# ---- Bootstrap sizes ------------------------------------------------------------
# Brief: 1,000 GMM resamples, 2,000 beta-difference resamples.
# QUICK_TEST = TRUE shrinks them for fast synthetic test runs only.
QUICK_TEST   <- FALSE
N_BOOT_GMM   <- if (QUICK_TEST) 50  else 1000
N_BOOT_BETA  <- if (QUICK_TEST) 50  else 2000
N_BOOT_DECLINE <- if (QUICK_TEST) 60 else 500   # cluster bootstrap of regional slope differences (16_longitudinal.R; lme refits)
SEED         <- 20261029

# ---- Parallel computing (Linux forks; results are identical to a serial run) -------------
# Bootstraps, mixture fits and sensitivity sets run in parallel. 1 = serial.
N_CORES <- as.integer(Sys.getenv("AMYG_CORES", unset = min(64, max(1, parallel::detectCores() - 4))))

# ---- Study-wide filters -----------------------------------------------------------
AGE_MIN <- 50
SMALL_CELL <- 5         # no statistics (means, CIs, tests) for groups smaller than this
# 2026-12-10: counts are shown as they are (no "<5" masking); set TRUE to restore masking
SUPPRESS_SMALL_COUNTS <- FALSE
MIN_N_MODEL <- 30       # models with fewer participants are skipped (F4)

# ---- TRIAD diagnosis (confirmed by user, 2026-10-29) -------------------------------
TRIAD_DX_COL          <- "Probable_DX"
TRIAD_DX_FALLBACK_COL <- "Confirmed_DX"   # used when TRIAD_DX_COL is missing; NULL = no fallback
# Clinical category of each label: "CU", "AD" (AD-spectrum impairment) or "NAD" (non-AD impairment).
TRIAD_DX_MAP <- c(
  # cognitively unimpaired
  "CN" = "CU", "CN (Y)" = "CU", "CN(Y)" = "CU", "CN (PART)" = "CU", "CN(PART)" = "CU", "CN(PART?)" = "CU",
  "CN/PART" = "CU", "CN (SNAP)" = "CU", "CN (vascular)" = "CU",
  "SCI" = "CU", "SCI/CN" = "CU", "SCC" = "CU",
  # AD-spectrum impairment (incl. atypical and mixed)
  "MCI" = "AD", "aMCI" = "AD", "non amnestic MCI" = "AD", "nonamnestic MCI dysexecutive" = "AD",
  "early MCI" = "AD", "Late MCI" = "AD",
  "AD" = "AD", "mild AD" = "AD", "Mild AD" = "AD", "early AD" = "AD", "atypical AD" = "AD", "AD/PPA" = "AD",
  "EOAD" = "AD", "EOAD (frontal)" = "AD", "Possible EOAD" = "AD", "frontal AD" = "AD", "PCA" = "AD",
  "PPA logopenic" = "AD", "logopenic PPA" = "AD", "LvPPA" = "AD",
  "Mixed dementia" = "AD", "Mixed pathology" = "AD",
  # non-AD impairment
  "MCI not due to AD" = "NAD", "MCI (PART)" = "NAD", "vMCI" = "NAD", "VCI" = "NAD", "CAA" = "NAD",
  "FTD" = "NAD", "Probable FTD" = "NAD", "FTD/ALS" = "NAD", "FTD-P (MAPT mutation?) - PPA" = "NAD",
  "nfvPPA" = "NAD", "svPPA FTD" = "NAD", "CBD" = "NAD", "PSP" = "NAD", "possible PSP" = "NAD",
  "suspected PSP" = "NAD", "Hippocampal sclerosis" = "NAD", "non-AD" = "NAD", "non-AD dementia" = "NAD",
  "Myotonic Dystrophy" = "NAD"
  # "Unknown" and any label not listed -> unclassified
)
# Diagnoses dropped from the study (flow step), decision 2026-10-30
TRIAD_DX_EXCLUDE <- c("Myotonic Dystrophy")
# SCI/SCC count as CU only when visit CDR (global) < 0.5.
TRIAD_SCI_LABELS <- c("SCI", "SCI/CN", "SCC")
TRIAD_SCI_MAX_CDR <- 0.5

# Groups used in Table 1 and figure colours (both cohorts):
#   CU      = cognitively unimpaired (TRIAD map above; ADNI dx_DIAGNOSIS == 1)
#   CI A+   = impaired with centiloid >= CL_CUTOFF (AD spectrum or non-AD)
#   CI A-   = impaired with centiloid <  CL_CUTOFF
# CU-vs-CI analyses: TRIAD CI = AD-spectrum label AND centiloid >= 24 (non-AD and A- excluded);
#                    ADNI CI = dx_DIAGNOSIS 2 or 3 (brief).
# Main amyloid status in BOTH cohorts = centiloid >= CL_CUTOFF (user decision 2026-10-29).
# Cohort-specific statuses (ADNI amy_AMYLOID_STATUS; TRIAD CL_amyloid_status, 20 CL) = sensitivity (F6).

# ---- Checkpoint 2: ADNI behavioural measure (awaiting user decision) -------------
ADNI_BEHAV_MEASURE <- "npi_NPITOTAL"   # or "npiq_NPISCORE"
ADNI_MBI_CUTOFF    <- NA               # NA = top quintile among CU: score above the CU 80th percentile (gave >= 2, 2026-12-10)
TRIAD_MBI_MEASURE  <- "mbic_total_score"
TRIAD_MBI_CUTOFF   <- NA               # same rule (gave >= 3, 2026-12-10); a number here forces a fixed cut-off

# ---- Amyloid ---------------------------------------------------------------------
CL_CUTOFF <- 24   # main amyloid status, both cohorts
# TRIAD centiloid from neocortical [18F]AZD4694 SUVR when CL is missing: CL = (SUVR - 1.2152) / 1.2881 * 100
TRIAD_AZD_COL <- "Neocortical_AZD4694"
triad_cl_from_azd <- function(suvr) (suvr - 1.2152) / 1.2881 * 100
# Missing centiloid at a scan, filled from the same participant's other amyloid measurements (both cohorts):
#   within AMY_WINDOW_DAYS: nearest value (continuous centiloid and status);
#   beyond: status only -> A+ if an EARLIER measurement was >= CL_CUTOFF, A- if a LATER one was < CL_CUTOFF.
AMY_WINDOW_DAYS <- 365

# ---- Memory composites (15, 16) ----------------------------------------------------------
#   Same tests for every participant; each TEST weighs equally (subscores z-scored, then averaged within test).
#   TRIAD (revised 2026-12-09): LM (IR, DR), FCSRT free recall (IR, DR), RAVLT (A6, A7).
#     A test counts as present when its MEM_REQUIRED subscores are observed; RAVLT needs A7 only, and a missing A6
#     (np_file scans) is multiply imputed. >= 2 present tests are needed; a missing third test is multiply imputed.
#   ADNI : RAVLT composite (trial 6, delayed recall), complete cases only (single test, no imputation).
MEM_TESTS <- list(
  TRIAD = list(LM = c("logical_memory_imm_total_score_ir", "logical_mem_del_total_score_dr"),
               FCSRT = c("fcsrt_total_free_ir", "fcsrt_total_free_dr"),
               RAVLT = c("ravlt_trial_a6_raw", "ravlt_trial_a7_raw")),
  ADNI  = list(RAVLT = c("neurobat_AVTOT6", "neurobat_AVDELTOT")))
MEM_REQUIRED <- list(TRIAD = list(RAVLT = "ravlt_trial_a7_raw"))   # tests not listed: all their subscores are required
# A6 imputation model (mice PMM): A7, age, sex, education, diagnosis, these columns, and the analysis ROI SUVRs
A6_COL <- "ravlt_trial_a6_raw"; A7_COL <- "ravlt_trial_a7_raw"
A6_EXTRA_PRED <- c("np_language")   # ravlt_source dropped 2026-12-09: not meaningful (user); np_file level had no observed A6
RAVLT_SRC_COMPARE <- c("sheet", "np_file+update_20261209")   # A6 ~ A7 x source test (scans with both)
if (MEM_VARIANT == "A7") { MEM_TESTS$TRIAD$RAVLT <- A7_COL; MEM_REQUIRED$TRIAD$RAVLT <- A7_COL }   # previous composite
MEM_MIN_TESTS <- c(TRIAD = 2, ADNI = 1)
MEM_LABEL <- c(TRIAD = "Memory composite (z)", ADNI = "RAVLT composite (z)")   # TRIAD tests: LM, FCSRT, RAVLT (see MEM_TESTS)
MI_M <- 20; MI_MAXIT <- 10           # multiple imputation (mice, predictive mean matching)

# ---- Clinical-by-stage boxplots (15_staging_clinical_contrast.R) ---------------------------
BOX_MEASURES <- c("cl", "memory_z", "cdrsb", "mbi_meas")       # rows of the figure (max 4 for one page)
BOX_LABELS <- list(cl = list(title = "Centiloids", y = "Centiloids"), memory_z = list(title = "Memory", y = "Memory composite (z)"),
                   cdrsb = list(title = "CDR-SB", y = "CDR-SB"), mbi_meas = list(title = "Neuropsychiatric symptoms", y = "MBI-C (TRIAD) / NPI (ADNI)"),
                   mmse = list(title = "MMSE", y = "MMSE"))
FIG_SHOW_POINTS <- TRUE   # jittered participant points as in the previous paper; FALSE = boxes only (figure fully aggregate)

# ---- Entorhinal cortex derived from Braak II = CA1 + entorhinal (exact, nested masks) -----
# Amygdala ROI (2026-11-25): the ERODED amygdala used in the Braak masks (suvr_b3_amyg, 803 voxels) for every analysis,
# so the amygdala, Braak staging and the alternative staging (braak2_amyg / braak3_noamyg) share one definition.
# The whole amygdala (suvr_amyg_bilat, 2471 voxels) is kept as "amyg_whole": comparator for the subregions (which
# partition the whole ROI, not the eroded one) and for the ROI check only.
AMYG_COL <- "suvr_b3_amyg"; AMYG_WHOLE_COL <- "suvr_amyg_bilat"; VOX_AMYG_ERODED <- 803; VOX_AMYG_WHOLE <- 2471
VOX_BRAAK2 <- 1659; VOX_CA1 <- 918    # entorhinal = (1659 x Braak II - 918 x CA1) / 741

# ---- Event-based model (17_event_based_model.R) ----------------------------------------------
EBM_EVENTS <- c(braak1 = "Transentorhinal (Braak I)", ento = "Entorhinal", ca1 = "CA1", amyg = "Amygdala",
                prc = "Perirhinal", php = "Parahippocampal", fus = "Fusiform", braak4 = "Braak IV", braak5 = "Braak V", braak6 = "Braak VI")
LING_COL <- "suvr_lingual"     # lingual (+ "_blur" in TRIAD): supplementary EBM only (not part of Braak III here)
EBM_EVENTS_LINGUAL <- append(EBM_EVENTS, c(ling = "Lingual"), after = which(names(EBM_EVENTS) == "fus"))
FUS_COL <- "suvr_fusiform"   # fusiform column (+ "_blur" in TRIAD); the event is skipped while the column is absent
N_BOOT_EBM <- if (QUICK_TEST) 20 else 1000

# ---- Subregion voxel counts (bilateral, voxel-weighted) ------------------------------
SUBREGION_VOXELS <- list(
  bl  = c(l = 172, r = 203),
  lat = c(l = 271, r = 300),
  nuc = c(l = 152, r = 179)
)


# ---- TRIAD PET sites / scanners ----------------------------------------------------------
# Scan-level column naming the site; NULL or absent -> site analyses are skipped (logged).
TRIAD_SITE_COL <- "site"
TRIAD_SITE_MAP <- c(MNI = "MNI", VMED = "VMED", CONC = "Concordia")  # raw value -> label
# TRIAD _blur (_alt) images: scanner-specific kernel to 6 mm FWHM in standard space (site-harmonised).

# Sites for the TRIAD MK-6240 sets (main, QC sensitivity, blurred sensitivity: same sample). NULL = all sites.
# Decision 2026-10-30: MNI only (VMED cannot be harmonised; CONC unblurred ~15% low; all clinical data are MNI).
TRIAD_MAIN_SITES <- "MNI"
# Tau-clinical association analyses (05, 06, 16 regional decline, 22, 23): CU + CI A+ only (CI A- excluded; 2026-12-09)
ASSOC_GROUPS <- c("CU", "CI A+")
# Sites for TRIAD flortaucipir (bridge thresholds and head-to-head FTP scans). NULL = all sites (MNI + CONC; no VMED FTP).
TRIAD_FTP_SITES <- "MNI"   # decision 2026-10-30
# Head-to-head sensitivity: MNI + Concordia subcohort, same-site pairs, blurred MK-6240 (CONC unblurred is ~15% low),
# each tracer staged with its MNI thresholds (TRIAD_MK_blur, TRIAD_AV_blur; CONC blurred within ~5% / ~3%).
H2H_MERGED_SITES <- c("MNI", "Concordia")
# Head-to-head pairs: the MK-6240 scan must come from TRIAD_MAIN_SITES (thresholds are fitted there).

# ADNI MK-6240: borrow thresholds for ROIs whose own fit is unstable from this set (NULL = do not borrow;
# those ROIs then block staging). Cross-cohort convergence supports e.g. "TRIAD_MK_blur".
ADNI_MK_BORROW_FROM <- "TRIAD_MK_blur"   # only used if ADNI MK-6240 is staged (currently A only: convergence + correlations)

# ---- Longitudinal (16_longitudinal.R) ------------------------------------------------------
# Follow-up tau scans: same tracer, not QC FAIL, same site as the main set (TRIAD: TRIAD_MAIN_SITES),
# staged with the baseline thresholds. Stage stability uses the last scan at least LONG_MIN_GAP_DAYS after baseline.
LONG_MIN_GAP_DAYS <- 365

# ---- GMM checks (11_gmm_checks.R) --------------------------------------------------------
GMM_SUBSAMPLE_N    <- c(91, 140, 200, 300)
GMM_SUBSAMPLE_REPS <- if (QUICK_TEST) 10 else 200

# ---- Between-region beta differences (D) --------------------------------------------
EQUIV_BOUND <- 0.10   # smallest standardised-beta difference of interest (equivalence, 90% CI)

# ---- TRIAD head-to-head MK-6240 vs flortaucipir --------------------------------------
H2H_MAX_GAP_DAYS <- 365   # closest MK/FTP pair per participant, both scans not FAIL

# ---- Figures ------------------------------------------------------------------------
FIG_SHOW_SMALL_COUNTS <- !SUPPRESS_SMALL_COUNTS   # TRUE only for final publication figures produced on the server

# ---- Labels -----------------------------------------------------------------------
REGION_LABELS <- c(amyg = "Amygdala", amyg_whole = "Whole amygdala", prc = "Perirhinal", ca1 = "CA1",
                   bl = "Basal", lat = "Lateral", nuc = "Centro-medial")
MAIN_REGIONS <- c("ca1", "amyg", "prc")   # 2026-11-25: stage order, amygdala (reference) in the middle
# Region families for the shared-vs-unique variance analysis (22_incremental_fit.R, 23_h2h_associations.R)
INC_FAMILIES <- list(main = c("ca1", "amyg", "prc"),
                     mtl  = c("braak1", "ento", "ca1", "amyg", "prc", "php"),
                     amygdala_subregions = c("bl", "lat", "nuc"))
INC_LABELS <- c(amyg = "Amygdala", prc = "Perirhinal", ca1 = "CA1", braak1 = "Transentorhinal", ento = "Entorhinal",
                php = "Parahippocampal", bl = "Basal", lat = "Lateral", nuc = "Centro-medial")
INC_COLS <- c(amyg = "#C0392B", prc = "#2E86C1", ca1 = "#27AE60", braak1 = "#8E44AD", ento = "#E67E22", php = "#16A085",
              bl = "#922B21", lat = "#D68910", nuc = "#F1948A")   # lat amber (2026-11-25): distinguishable from nuc; matches the mask figure
SUB_REGIONS  <- c("bl", "lat", "nuc")
BRAAK_ROIS   <- paste0("braak", 1:6)
ALT_ROIS     <- c("braak2_amyg", "braak3_noamyg")
GMM_ROIS     <- c(MAIN_REGIONS, SUB_REGIONS, BRAAK_ROIS, ALT_ROIS)
