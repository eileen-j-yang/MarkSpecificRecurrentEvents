################################################################################
# Supplementary Figures 3-5: one-covariate setting beta(v) = -0.5 + 0.5v under
#   SFigure 3: censoring levels (tau_c = 10000, 3, 1.5, 0.75)
#   SFigure 4: within-subject gap time dependence (var_g = 0, 0.25, 0.5, 0.75, 1)
#   SFigure 5: within-subject mark dependence (var_m = 0, 0.25, 0.5, 0.75, 1)
#
# Usage (from the Simulations/ folder): Rscript 05_sfigs_3_5.R
################################################################################

source("sim_setup.R")
suppressPackageStartupMessages({
  library(ggplot2)
  library(ggpubr)
})
dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)

tb <- -0.5 + 0.5 * marks_onecov

sensitivity_summary <- function(configs, labels) {
  do.call(rbind, lapply(seq_along(configs), function(k) {
    ms <- read_tasks_onecov(analysis_files(paste0(configs[k], "__ms")))
    nm <- read_tasks_onecov(analysis_files(paste0(configs[k], "__nonms")))
    rbind(cbind(level = labels[k], Method = "MS (mark-specific h)",
                summarize_onecov(ms$est, ms$se, marks_onecov, tb, strict = TRUE)),
          cbind(level = labels[k], Method = "non MS",
                summarize_onecov(nm$est, nm$se, marks_onecov, tb, strict = FALSE)))
  }))
}

figs <- list(
  sfig3_censoring = list(
    configs = paste0("cens_tau_", c(10000, 3, 1.5, 0.75)),
    labels = c("0% censoring", "25% censoring", "50% censoring", "75% censoring"),
    title = "Average Estimated Betahat(v) and Coverage Probabilities at Different Censoring Levels"),
  sfig4_gap_dependence = list(
    configs = paste0("gapdep_vg_", c(0, 0.25, 0.5, 0.75, 1)),
    labels = paste("Vg =", c(0, 0.25, 0.5, 0.75, 1)),
    title = "Average Estimated Betahat(v) and Coverage Probabilities at Different Vg Levels"),
  sfig5_mark_dependence = list(
    configs = paste0("markdep_vm_", c(0, 0.25, 0.5, 0.75, 1)),
    labels = paste("Vm =", c(0, 0.25, 0.5, 0.75, 1)),
    title = "Average Estimated Betahat(v) and Coverage Probabilities at Different Vm Levels")
)

for (nm in names(figs)) {
  f <- figs[[nm]]
  res <- sensitivity_summary(f$configs, f$labels)
  res$level <- factor(res$level, levels = f$labels)
  write.csv(res, file.path(RESULTS_DIR, paste0(nm, "_summary.csv")), row.names = FALSE)
  fig <- plot_est_cov(res, f$title, facet = "level",
                      est_breaks = seq(-0.45, 0, 0.1))
  ggsave(file.path(RESULTS_DIR, paste0(nm, ".png")), fig, width = 10, height = 6, dpi = 400, bg = "white")
}
