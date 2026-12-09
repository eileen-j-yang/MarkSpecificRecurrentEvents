################################################################################
# Generate simulated datasets for one batch and one cluster task.
#
# Usage (from the Simulations/ folder):
#   Rscript 01_generate_data.R <batch> [task]
# where <batch> is a name in `batches` (sim_setup.R) and task is the array
# index (default: SLURM_ARRAY_TASK_ID). Writes data/<config>/taskNNN.rds, a
# list of `reps` datasets, for each saved configuration of the batch.
################################################################################

source("sim_setup.R")

args <- commandArgs(trailingOnly = TRUE)
batch <- args[1]
if (is.na(batch) || !batch %in% names(batches))
  stop("First argument must be one of: ", paste(names(batches), collapse = ", "))
task <- task_id(args)

set.seed(seed_for_task(task))
datalists <- generate_batch(batch)

keep <- batches[[batch]]$keep
if (is.null(keep)) keep <- names(datalists)
for (config in keep) {
  save_rds(datalists[[config]], data_file(config, task))
  pc <- mean(sapply(datalists[[config]], proportion_all_censored))
  message(sprintf("%s task %d: %d datasets, %.1f%% subjects fully censored",
                  config, task, length(datalists[[config]]), 100 * pc))
}
