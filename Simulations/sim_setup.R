################################################################################
# Simulation settings (Section 4 and Supplementary Materials) and shared
# helpers for the run and summary scripts. Source from the Simulations/ folder.
#
# Every cluster task t uses set.seed(12345 + t). One-covariate settings use
# 100 tasks x 10 replications; quadratic settings 200 tasks x 5 replications;
# the 30-covariate setting 100 tasks x 1 replication.
################################################################################

FUNCTIONS_DIR <- Sys.getenv("MSR_FUNCTIONS_DIR", "../Functions")
DATA_DIR      <- Sys.getenv("MSR_SIM_DATA_DIR", "data")
OUTPUT_DIR    <- Sys.getenv("MSR_SIM_OUTPUT_DIR", "output")
RESULTS_DIR   <- Sys.getenv("MSR_SIM_RESULTS_DIR", "results")

source(file.path(FUNCTIONS_DIR, "msr_estimation.R"))
source(file.path(FUNCTIONS_DIR, "msr_datagen.R"))
source(file.path(FUNCTIONS_DIR, "msr_simulation.R"))

seed_for_task <- function(task) 12345 + task

## ---------------------------------------------------------------------------
## Data-generating mechanisms
## ---------------------------------------------------------------------------

# Main one-covariate design: n = 1000 subjects, J = 5 gap times,
# var_g = 0.25, var_m = 0.65, tau_c = 3 (~25% of subjects fully censored),
# beta0 = 0.3 in lambda0(t, v) = exp(beta0 v)(t + v), Z ~ Bern(0.5).
base_onecov <- list(n = 1000, J = 5, var_g = 0.25, var_m = 0.65, tau_c = 3,
                    beta0 = 0.3, beta1 = -0.5)

linear_config <- function(...) modifyList(base_onecov, list(generator = "linear", ...))
quad_config <- function(...) modifyList(base_onecov, list(generator = "quadratic", ...))

# 30 covariates, n = 10000 (Section 4.2). beta(v) = alpha + gamma * v.
# Covariates 1-5 and 11-30 are Bern(0.5); covariates 6-10 are Unif(0, 1).
multicov_alpha <- c(-0.5, 0.4, rep(0, 28))
multicov_gamma <- c(0.5, -0.6, 0.3, 0.3, 0.3, -0.6, -0.6, -0.6,
                    0, -0.1, -0.2, -0.3, -0.4, -0.5, -0.6, -0.7, -0.8, -0.9,
                    0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1, 1.2)
multicov_types <- c(rep("binary", 5), rep("continuous", 5), rep("binary", 20))

# A batch is generated in one R session from set.seed(12345 + task): its
# configurations are generated in the listed order, `reps` datasets each.
# For the sensitivity analyses the order matches the original runs, so the
# seeded datasets are reproduced exactly; `keep` lists the configurations that
# are saved and analysed.
batches <- list(
  linear_b2_pos = list(reps = 10, configs = list(
    "linear_b2_0.5" = linear_config(beta2 = 0.5))),
  linear_b2_neg = list(reps = 10, configs = list(
    "linear_b2_-1.5" = linear_config(beta2 = -1.5))),
  quad_b2_pos = list(reps = 5, configs = list(
    "quad_b2_0.5" = quad_config(beta2 = 0.5))),
  quad_b2_neg = list(reps = 5, configs = list(
    "quad_b2_-1.5" = quad_config(beta2 = -1.5))),
  multicov30 = list(reps = 1, configs = list(
    "multicov30" = list(generator = "multicov", n = 10000, J = 5, var_g = 0.25,
                        var_m = 0.65, tau_c = 3, beta0 = 0.3))),
  # Censoring levels (SFigure 3): tau_c = 10000, 3, 1.5, 0.75 give about
  # 0%, 25%, 50%, 75% of subjects with all gap times censored.
  cens_A = list(reps = 10, keep = c("cens_tau_10000", "cens_tau_3", "cens_tau_1.5"),
                configs = setNames(lapply(c(10000, 3, 2.5, 2, 1.5, 1, 0.5), function(tc)
                  linear_config(beta2 = 0.5, tau_c = tc)),
                  paste0("cens_tau_", c(10000, 3, 2.5, 2, 1.5, 1, 0.5)))),
  cens_B = list(reps = 10, keep = "cens_tau_0.75",
                configs = setNames(lapply(c(0.75, 0.7, 0.6), function(tc)
                  linear_config(beta2 = 0.5, tau_c = tc)),
                  paste0("cens_tau_", c(0.75, 0.7, 0.6)))),
  # Within-subject gap time dependence (SFigure 4)
  gapdep = list(reps = 10,
                configs = setNames(lapply(c(0, 0.25, 0.5, 0.75, 1), function(v)
                  linear_config(beta2 = 0.5, var_g = v)),
                  paste0("gapdep_vg_", c(0, 0.25, 0.5, 0.75, 1)))),
  # Within-subject mark dependence (SFigure 5)
  markdep = list(reps = 10,
                 keep = paste0("markdep_vm_", c(0, 0.25, 0.5, 0.75, 1)),
                 configs = setNames(lapply(c(0, 0.25, 0.35, 0.5, 0.65, 0.75, 1), function(v)
                   linear_config(beta2 = 0.5, var_m = v)),
                   paste0("markdep_vm_", c(0, 0.25, 0.35, 0.5, 0.65, 0.75, 1))))
)

generate_dataset <- function(cfg) {
  switch(cfg$generator,
    linear = gen_linear_ms_data(cfg$n, cfg$J, cfg$var_g, cfg$var_m, cfg$tau_c,
                                cfg$beta0, cfg$beta1, cfg$beta2),
    quadratic = gen_numeric_ms_data(cfg$n, cfg$J, cfg$var_g, cfg$var_m, cfg$tau_c,
                                    cfg$beta0, alpha = cfg$beta1, gamma = cfg$beta2,
                                    mark_fn = function(v) v^2,
                                    covariate_types = "binary"),
    multicov = gen_numeric_ms_data(cfg$n, cfg$J, cfg$var_g, cfg$var_m, cfg$tau_c,
                                   cfg$beta0, alpha = multicov_alpha,
                                   gamma = multicov_gamma,
                                   mark_fn = function(v) v,
                                   covariate_types = multicov_types))
}

# Generate all configurations of a batch (RNG must already be seeded).
generate_batch <- function(batch_name) {
  b <- batches[[batch_name]]
  lapply(b$configs, function(cfg) lapply(seq_len(b$reps), function(r) generate_dataset(cfg)))
}

batch_of_config <- function(config) {
  names(batches)[vapply(batches, function(b) config %in% names(b$configs), logical(1))]
}

config_of <- function(config) batches[[batch_of_config(config)]]$configs[[config]]

true_beta <- function(config, marks) {
  cfg <- config_of(config)
  switch(cfg$generator,
         linear = cfg$beta1 + cfg$beta2 * marks,
         quadratic = cfg$beta1 + cfg$beta2 * marks^2,
         multicov = sapply(marks, function(v) multicov_alpha + multicov_gamma * v))
}

## ---------------------------------------------------------------------------
## Analyses: one per (data configuration, method)
## ---------------------------------------------------------------------------

marks_onecov <- seq(0.1, 0.9, 0.1)
hrange_uniform <- seq(0.05, 0.80, 0.01)
# Mark-specific bandwidths chosen to capture ~1000 observed events per mark
h_linear_b2_0.5 <- c(0.3, 0.2, 0.15, 0.15, 0.1, 0.075, 0.075, 0.075, 0.05)
h_quad_b2_0.5 <- c(0.25, 0.175, 0.15, 0.125, 0.11, 0.1, 0.085, 0.075, 0.065)

ms_manual <- function(h, marks = marks_onecov, covars = "Zi")
  list(method = "ms", bandwidth = "manual", h = h, marks = marks, covars = covars)
ms_uniform <- function(rng = "fresh")
  list(method = "ms", bandwidth = "uniform", hrange = hrange_uniform,
       marks = marks_onecov, covars = "Zi", rng = rng)
nonms <- function(marks = marks_onecov, covars = "Zi")
  list(method = "nonms", marks = marks, covars = covars)

sens_configs <- c(batches$cens_A$keep, batches$cens_B$keep,
                  names(batches$gapdep$configs), batches$markdep$keep)

analyses <- c(
  list(
    # Tables 1-2, SFigure 1 (linear beta(v))
    "linear_b2_0.5__ms"    = c(config = "linear_b2_0.5", ms_manual(h_linear_b2_0.5)),
    "linear_b2_0.5__nonms" = c(config = "linear_b2_0.5", nonms()),
    # The uniform-bandwidth fits were run in the same R session as the data
    # generation, so the RNG continues from the end of data generation.
    "linear_b2_-1.5__ms"    = c(config = "linear_b2_-1.5", ms_uniform(rng = "after_datagen")),
    "linear_b2_-1.5__nonms" = c(config = "linear_b2_-1.5", nonms()),
    # Tables 1-2, SFigure 2 (quadratic beta(v))
    "quad_b2_0.5__ms"     = c(config = "quad_b2_0.5", ms_manual(h_quad_b2_0.5)),
    "quad_b2_0.5__nonms"  = c(config = "quad_b2_0.5", nonms()),
    "quad_b2_-1.5__ms"    = c(config = "quad_b2_-1.5", ms_uniform()),
    "quad_b2_-1.5__nonms" = c(config = "quad_b2_-1.5", nonms()),
    # Figure 2 (30 covariates; h captures ~5000 observed events per mark)
    "multicov30__ms" = c(config = "multicov30",
                         ms_manual(h = c(0.08, 0.06, 0.04), marks = c(0.3, 0.5, 0.7),
                                   covars = paste0("Zi", 1:30))),
    "multicov30__nonms" = c(config = "multicov30",
                            nonms(marks = c(0.3, 0.5, 0.7), covars = paste0("Zi", 1:30))),
    # Section 4.4: MWCR on the Table 1 line 1 datasets, v = 0.5, h = 0.1
    "linear_b2_0.5__mwcr" = list(config = "linear_b2_0.5", method = "mwcr",
                                 marks = 0.5, h = 0.1, covars = "Zi",
                                 resamples = 1000)
  ),
  # SFigures 3-5
  setNames(lapply(sens_configs, function(cf) c(config = cf, ms_manual(h_linear_b2_0.5))),
           paste0(sens_configs, "__ms")),
  setNames(lapply(sens_configs, function(cf) c(config = cf, nonms())),
           paste0(sens_configs, "__nonms"))
)

## ---------------------------------------------------------------------------
## Helpers
## ---------------------------------------------------------------------------

task_id <- function(args = commandArgs(trailingOnly = TRUE), position = 2) {
  if (length(args) >= position) return(as.integer(args[position]))
  t <- Sys.getenv("SLURM_ARRAY_TASK_ID")
  if (t == "") stop("Give the task id as an argument or via SLURM_ARRAY_TASK_ID.")
  as.integer(t)
}

data_file <- function(config, task) file.path(DATA_DIR, config, sprintf("task%03d.rds", task))
output_file <- function(analysis, task) file.path(OUTPUT_DIR, analysis, sprintf("task%03d.rds", task))

# Task output files of an analysis, in task order.
analysis_files <- function(analysis, dir = OUTPUT_DIR) {
  f <- list.files(file.path(dir, analysis), pattern = "\\.rds$", full.names = TRUE)
  f[order(as.integer(gsub("\\D", "", basename(f))))]
}

save_rds <- function(x, file) {
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  saveRDS(x, file)
}
