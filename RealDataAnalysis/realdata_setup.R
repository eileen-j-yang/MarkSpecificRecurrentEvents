################################################################################
# Data application (Section 5): settings and shared helpers.
# Source from the RealDataAnalysis/ folder.
#
# The MSQC/MAPS opioid refill data contain protected health information and
# are not distributed with this repository (see README.md). Set
#   MSR_OPIOID_DATA        path to the gap-time file opioid.rds (default: the
#                          synthetic data set data/opioid_synthetic.rds)
#   MSR_REAL_OUTPUT_DIR    where fitted models are written   (default output/)
#   MSR_REAL_RESULTS_DIR   where tables and figures go       (default results/)
#
# opioid.rds has one row per refill period with columns
#   id, SeqNum, episode, t.start, t.stop, Event, Tij, TotTij, Ci, Xij, Deltaij,
#   NumObsi, Si   gap-time structure (as described in msr_estimation.R)
#   ome, sqome    dosage in oral morphine equivalents and its square root
#   Vij, Vij_nosqrt  (earlier mark definitions; not used)
#   all remaining columns are the patient-level covariates of Supplementary
#   Table 1 (factors and numeric pre-operative prescription counts).
################################################################################

FUNCTIONS_DIR <- Sys.getenv("MSR_FUNCTIONS_DIR", "../Functions")
# Default: the synthetic data set shipped in data/ (00_make_synthetic_data.R);
# set MSR_OPIOID_DATA to the path of opioid.rds to analyse the study data.
OPIOID_DATA   <- Sys.getenv("MSR_OPIOID_DATA", "data/opioid_synthetic.rds")
# Runs on the synthetic data set (00_make_synthetic_data.R) write to separate
# folders so they are never mixed up with the results of the paper.
SYNTHETIC     <- grepl("synthetic", basename(OPIOID_DATA))
OUTPUT_DIR    <- Sys.getenv("MSR_REAL_OUTPUT_DIR", if (SYNTHETIC) "output_synthetic" else "output")
RESULTS_DIR   <- Sys.getenv("MSR_REAL_RESULTS_DIR", if (SYNTHETIC) "results_synthetic" else "results")

source(file.path(FUNCTIONS_DIR, "msr_estimation.R"))

## ---------------------------------------------------------------------------
## Analysis settings
## ---------------------------------------------------------------------------

# Dosages of interest (OMEs), marks on the square-root-normalized scale and
# bandwidths (Supplementary Table 2). The marks are
# sqrt(dose) / (sqrt(max ome) - sqrt(min ome)) with max = 21,600 OMEs, i.e.
# sqrt(dose / 21600) (the smallest dosage is ~0), rounded as below.
doses <- c(50, 100, 150, 300, 450)
marks <- c(0.04811252, 0.06804138, 0.08333333, 0.1178511, 0.1443376)
hlist <- c(0.01, 0.01, 0.01, 0.03, 0.05)

# Columns of opioid.rds that are not covariates
structure_cols <- c("id", "SeqNum", "t.start", "t.stop", "Event", "ome", "sqome",
                    "Tij", "Vij", "sqVij", "Deltaij", "TotTij", "episode", "Ci",
                    "Xij", "NumObsi", "Si")

# Covariate labels (Supplementary Tables 1 and 3)
covariate_labels <- c(
  AGE = "Age", sex = "Sex", BMI = "BMI", RACE = "Race", diabetes = "Diabetes",
  smoker = "Smoking", functional_status = "Functional Status",
  ventilator = "Ventilator", copd = "Chronic Obstructive Pulmonary Disease",
  ascites = "Ascites", sleep_apnea = "Sleep Apnea",
  chf = "Congestive Heart Failure", hypertension = "Hypertension",
  dialysis = "Dialysis", cancer = "Cancer",
  chronic_condition = "Chronic Condition", preop_sepsis = "Sepsis",
  cpt_code = "Surgical Type", surgical_priority = "Surgical Priority",
  flg_inpatient = "Surgery Location", surgical_open = "Surgery Approach",
  preop_benzo_fill = "No. of Preoperative Prescriptions - Benzo",
  preop_gaba_fill = "No. of Preoperative Prescriptions - Gaba",
  preop_benzo_pill = "No. of Preoperative Fills - Benzo",
  preop_gaba_pill = "No. of Preoperative Fills - Gaba",
  preop_benzo_special_count = "No. of Prescribers by Specialty - Benzo",
  preop_gaba_special_count = "No. of Prescribers by Specialty - Gaba",
  preop_benzo_pharm_count = "No. of Pharmacies - Benzo",
  preop_gaba_pharm_count = "No. of Pharmacies - Gaba",
  preop_benzo_prod_count = "No. of Drug Products - Benzo",
  preop_gaba_prod_count = "No. of Drug Products - Gaba",
  preop_benzo_rxlength_ave = "Average Days Supply - Benzo",
  preop_gaba_rxlength_ave = "Average Days Supply - Gaba")

## ---------------------------------------------------------------------------
## Helpers
## ---------------------------------------------------------------------------

# Mark -> dosage (OMEs) as used to report the bandwidth ranges in
# Supplementary Table 2: (v * (sqrt(max ome) - sqrt(min ome)))^2.
mark_to_dose <- function(v, ome_range) {
  (v * (sqrt(ome_range[2]) - sqrt(ome_range[1])))^2
}

# "HR (lower, upper)" with 3 decimals, as in Supplementary Table 3
format_hr_ci <- function(hr, lo, hi) {
  sprintf("%.3f (%.3f, %.3f)", hr, lo, hi)
}

analysis_data_file <- function() file.path(OUTPUT_DIR, "opioid_analysis_data.rds")
model_file <- function() file.path(OUTPUT_DIR, "opioid_models.rds")

# Coding of the dummy covariates: term, variable, level, reference level
COVARIATE_MAP <- "covariate_map.csv"

# Model results written by 02_fit_models.R: mark-specific (dose, mark, h,
# covariate, beta, se) and non-mark-specific (covariate, beta, se) estimates.
load_model_results <- function() {
  f <- file.path(OUTPUT_DIR, c("ms_model_results.csv", "nonms_model_results.csv"))
  if (!all(file.exists(f))) stop("Model results not found in ", OUTPUT_DIR, "/: run 02_fit_models.R first.")
  list(ms = read.csv(f[1], stringsAsFactors = FALSE),
       nonms = read.csv(f[2], stringsAsFactors = FALSE))
}

# Add hazard ratios and 95% confidence limits
add_hr <- function(res, level = 0.95) {
  z <- qnorm(1 - (1 - level) / 2)
  res$HR <- exp(res$beta)
  res$HR_lower <- exp(res$beta - z * res$se)
  res$HR_upper <- exp(res$beta + z * res$se)
  res
}
