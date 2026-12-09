################################################################################
# Build the analytical data set of Section 5 from opioid.rds:
#   * complete cases (11,492 patients);
#   * mark = square-root-transformed dosage normalized to [0, 1];
#   * covariates expanded to treatment-coded dummy variables (63 terms).
#
# Usage (from the RealDataAnalysis/ folder): Rscript 01_prepare_data.R
# Output: output/opioid_analysis_data.rds
################################################################################

source("realdata_setup.R")
dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)

opioid <- readRDS(OPIOID_DATA)
opioid <- opioid[, setdiff(names(opioid), c("Vij", "Vij_nosqrt"))]

# Complete cases
cc <- na.omit(opioid)

# Mark: square-root dosage normalized to [0, 1]
sq <- sqrt(cc$ome)
cc$sqVij <- (sq - min(sq)) / (max(sq) - min(sq))
ome_range <- range(cc$ome)

# Covariates and their dummy coding (treatment contrasts, first level = reference)
covar_cols <- setdiff(names(cc), structure_cols)
covars_df <- cc[, covar_cols]
mm <- model.matrix(~ ., covars_df)
dummies <- data.frame(mm)[, -1]          # syntactic names, e.g. RACEBlack, BMI..25
terms <- names(dummies)

# The dummy terms must match the covariate map used for the tables and figures
covariate_map <- read.csv(COVARIATE_MAP, stringsAsFactors = FALSE)
if (!identical(terms, covariate_map$term))
  warning("Dummy covariate terms differ from covariate_map.csv.")

# Model data: gap-time structure, mark (Vij) and dummy covariates
model_data <- cbind.data.frame(
  cc[, c("id", "SeqNum", "t.start", "t.stop", "Event", "ome", "sqome", "Tij")],
  Vij = cc$sqVij,
  cc[, c("Deltaij", "TotTij", "episode", "Ci", "Xij", "NumObsi", "Si")],
  dummies)

saveRDS(list(cc = cc,                         # complete cases, original covariates
             model_data = model_data,         # model input
             covars = terms,
             covar_cols = covar_cols,
             ome_range = ome_range),
        analysis_data_file())

message(sprintf("Analytical data: %d subjects, %d records, %d observed refills, %d covariate terms",
                length(unique(model_data$id)), nrow(model_data),
                sum(model_data$Deltaij), length(terms)))
message(sprintf("Dosage range: %.2f - %.2f OMEs", ome_range[1], ome_range[2]))
