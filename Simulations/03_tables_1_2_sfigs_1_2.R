################################################################################
# Table 1 (average bias, coverage), Table 2 (empirical SD, average SE),
# Supplementary Figure 1 (linear beta(v)) and Supplementary Figure 2
# (quadratic beta(v)): one-covariate settings, 1000 replications.
#
# Usage (from the Simulations/ folder): Rscript 03_tables_1_2_sfigs_1_2.R
# Requires output/ of the analyses listed in `settings` below.
################################################################################

source("sim_setup.R")
suppressPackageStartupMessages({
  library(ggplot2)
  library(ggpubr)
})
dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)

settings <- data.frame(
  form   = c("Linear", "Linear", "Quadratic", "Quadratic"),
  betas  = c("(-0.5, 0.5)", "(-0.5, -1.5)", "(-0.5, 0.5)", "(-0.5, -1.5)"),
  config = c("linear_b2_0.5", "linear_b2_-1.5", "quad_b2_0.5", "quad_b2_-1.5"),
  ms_label = c("MS (mark-specific h)", "MS (uniform h)",
               "MS (mark-specific h)", "MS (uniform h)"),
  title = c("beta(v) = -0.5 + 0.5v", "beta(v) = -0.5 - 1.5v",
            "beta(v) = -0.5 + 0.5v^2", "beta(v) = -0.5 - 1.5v^2"),
  figure = c("sfig1a", "sfig1b", "sfig2a", "sfig2b"),
  stringsAsFactors = FALSE)

summaries <- do.call(rbind, lapply(seq_len(nrow(settings)), function(s) {
  st <- settings[s, ]
  tb <- true_beta(st$config, marks_onecov)
  ms <- read_tasks_onecov(analysis_files(paste0(st$config, "__ms")))
  nm <- read_tasks_onecov(analysis_files(paste0(st$config, "__nonms")))
  rbind(cbind(st[c("form", "betas")], Method = st$ms_label,
              summarize_onecov(ms$est, ms$se, marks_onecov, tb, strict = TRUE)),
        cbind(st[c("form", "betas")], Method = "non MS",
              summarize_onecov(nm$est, nm$se, marks_onecov, tb, strict = FALSE)))
}))
write.csv(summaries, file.path(RESULTS_DIR, "onecov_summary_all_marks.csv"), row.names = FALSE)

# Tables 1 and 2: marks 0.1, 0.3, 0.5, 0.7, 0.9
table_wide <- function(stats) {
  sub <- summaries[round(summaries$mark, 1) %in% c(0.1, 0.3, 0.5, 0.7, 0.9),
                   c("form", "betas", "Method", "mark", stats)]
  sub[stats] <- lapply(sub[stats], round, 3)
  reshape(sub, idvar = c("form", "betas", "Method"), timevar = "mark",
          direction = "wide")
}
table1 <- table_wide(c("avgbias", "covprob"))
table2 <- table_wide(c("empiricalSD", "avgSEhat"))
write.csv(table1, file.path(RESULTS_DIR, "table1_bias_coverage.csv"), row.names = FALSE)
write.csv(table2, file.path(RESULTS_DIR, "table2_empSD_avgSE.csv"), row.names = FALSE)
print(table1, row.names = FALSE)
print(table2, row.names = FALSE)

# Supplementary Figures 1 (linear) and 2 (quadratic): all marks
for (s in seq_len(nrow(settings))) {
  st <- settings[s, ]
  res <- summaries[summaries$form == st$form & summaries$betas == st$betas, ]
  fig <- plot_est_cov(res, paste("Average Estimated Betahat(v) and Coverage Probabilities:",
                                 st$title))
  ggsave(file.path(RESULTS_DIR, paste0(st$figure, "_", st$config, ".png")), fig,
         width = 12, height = 5, dpi = 400, bg = "white")
}
