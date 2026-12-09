################################################################################
# Fit the mark-specific model at the five dosages of interest and the
# non-mark-specific comparison model (Section 5.1).
#
# Usage (from the RealDataAnalysis/ folder): Rscript 02_fit_models.R
# Requires output/opioid_analysis_data.rds (01_prepare_data.R).
# Output: output/opioid_models.rds (full fits) and output/ms_model_results.csv,
#         output/nonms_model_results.csv (estimates and standard errors)
#
# Run time: several hours on one CPU (63 covariates, ~5,000-7,000 events
# per mark-specific fit).
################################################################################

source("realdata_setup.R")
ad <- readRDS(analysis_data_file())
dat <- ad$model_data
covars <- ad$covars

# Mark-specific model at each dosage (manual, mark-specific bandwidths)
t0 <- Sys.time()
ms <- fit_ms_recurrent(dat, covars, marks = marks, h = hlist)
ms$results$dose <- doses[match(ms$results$mark, marks)]
message("Mark-specific fits: ", format(Sys.time() - t0))
if (!all(ms$results$converged)) warning("Newton-Raphson did not converge at some marks.")

# Non-mark-specific model: weighted Cox model with weights 1 / R_i and robust
# variance on the same analytical records (observed gap times, plus the
# censored first gap time of subjects without refills).
stopifnot(identical(nrow(prepare_gap_data(dat)),
                    sum(!(dat$SeqNum > 1 & dat$Deltaij == 0))))
nonms <- fit_nonms_recurrent(dat, covars)

saveRDS(list(ms = ms, nonms = nonms$results, nonms_fit = nonms$fit,
             doses = doses, marks = marks, h = hlist),
        model_file())
write.csv(data.frame(dose = ms$results$dose, mark = ms$results$mark, h = ms$results$h,
                     covariate = ms$results$covariate, beta = ms$results$beta,
                     se = ms$results$se),
          file.path(OUTPUT_DIR, "ms_model_results.csv"), row.names = FALSE)
write.csv(nonms$results[, c("covariate", "beta", "se")],
          file.path(OUTPUT_DIR, "nonms_model_results.csv"), row.names = FALSE)
message("Saved model results to ", OUTPUT_DIR, "/")
