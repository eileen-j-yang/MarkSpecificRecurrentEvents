################################################################################
# Fit one method to the simulated datasets of one cluster task.
#
# Usage (from the Simulations/ folder):
#   Rscript 02_fit_models.R <analysis> [task]
# where <analysis> is a name in `analyses` (sim_setup.R), e.g.
# "linear_b2_0.5__ms", "linear_b2_0.5__nonms", "linear_b2_0.5__mwcr".
# Reads data/<config>/taskNNN.rds (run 01_generate_data.R first) and writes
# output/<analysis>/taskNNN.rds.
################################################################################

source("sim_setup.R")
suppressPackageStartupMessages(library(dplyr))

args <- commandArgs(trailingOnly = TRUE)
analysis <- args[1]
if (is.na(analysis) || !analysis %in% names(analyses))
  stop("First argument must be one of: ", paste(names(analyses), collapse = ", "))
task <- task_id(args)
a <- analyses[[analysis]]

set.seed(seed_for_task(task))
if (identical(a$rng, "after_datagen")) {
  # Regenerate the (identical) datasets in this session so the RNG state at
  # the start of bandwidth selection matches the original run.
  datalist <- generate_batch(batch_of_config(a$config))[[a$config]]
} else {
  datalist <- readRDS(data_file(a$config, task))
}

out <- switch(a$method,
  ms = sim_fit_ms(datalist, a$covars, a$marks, bandwidth = a$bandwidth,
                  h = a$h, hrange = a$hrange),
  nonms = sim_fit_nonms(datalist, a$covars, a$marks),
  mwcr = {
    start <- Sys.time()
    fits <- lapply(datalist, function(d)
      fit_mwcr(d, a$covars, a$marks, a$h, resamples = a$resamples))
    list(est = matrix(sapply(fits, `[[`, "est"), ncol = 1, dimnames = list(NULL, a$marks)),
         se = matrix(sapply(fits, `[[`, "se"), ncol = 1, dimnames = list(NULL, a$marks)),
         covars = a$covars, marks = a$marks, runtime = Sys.time() - start)
  })

out$analysis <- analysis
out$task <- task
save_rds(out, output_file(analysis, task))
message(sprintf("%s task %d done in %.1f %s", analysis, task,
                as.numeric(out$runtime), units(out$runtime)))
