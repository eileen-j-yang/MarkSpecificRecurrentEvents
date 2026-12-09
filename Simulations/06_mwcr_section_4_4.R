################################################################################
# Section 4.4: modified within-cluster resampling (MWCR; 1000 resamples) vs.
# the proposed weighted estimator, beta(v) = -0.5 + 0.5v, v = 0.5, h = 0.1,
# on the same 1000 datasets as line 1 of Tables 1-2. Also times one
# replication of each method.
#
# Usage (from the Simulations/ folder): Rscript 06_mwcr_section_4_4.R
################################################################################

source("sim_setup.R")
suppressPackageStartupMessages(library(dplyr))
dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)

truth <- true_beta("linear_b2_0.5", 0.5)
mwcr <- read_tasks_onecov(analysis_files("linear_b2_0.5__mwcr"))
ms <- read_tasks_onecov(analysis_files("linear_b2_0.5__ms"))
col <- which(abs(as.numeric(colnames(ms$est)) - 0.5) < 1e-8)

res <- data.frame(
  method = c("MWCR (1000 resamples)", "Proposed (mark-specific h)"),
  nreps = c(nrow(mwcr$est), nrow(ms$est)),
  avgbias = c(mean(mwcr$est - truth), mean(ms$est[, col] - truth)),
  avgSE = c(mean(mwcr$se), mean(ms$se[, col])),
  empiricalSD = c(sd(mwcr$est), sd(ms$est[, col])))
print(res, digits = 3)
write.csv(res, file.path(RESULTS_DIR, "section4_4_mwcr_vs_proposed.csv"), row.names = FALSE)

# Timing of one replication (first dataset of task 1)
if (file.exists(data_file("linear_b2_0.5", 1))) {
  d <- readRDS(data_file("linear_b2_0.5", 1))[[1]]
  t_ms <- system.time(fit_ms_recurrent(d, "Zi", 0.5, 0.1))["elapsed"]
  t_mwcr <- system.time(fit_mwcr(d, "Zi", 0.5, 0.1, resamples = 1000))["elapsed"]
  message(sprintf("One replication: proposed %.1f s, MWCR %.1f min", t_ms, t_mwcr / 60))
}
