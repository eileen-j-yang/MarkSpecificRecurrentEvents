################################################################################
# Figure 2: average bias and coverage probability of the 30 mark-specific
# coefficients at marks 0.3, 0.5, 0.7 (n = 10,000, 30 covariates), proposed
# mark-specific model vs. non-mark-specific model.
#
# Usage (from the Simulations/ folder): Rscript 04_figure_2.R
################################################################################

source("sim_setup.R")
suppressPackageStartupMessages({
  library(ggplot2)
  library(ggpubr)
})
dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)

marks <- analyses[["multicov30__ms"]]$marks
truth <- true_beta("multicov30", marks)          # 30 x 3

read_multicov <- function(analysis) {
  tasks <- lapply(analysis_files(analysis), read_task)
  list(est = unlist(lapply(tasks, `[[`, "est"), recursive = FALSE),
       se = unlist(lapply(tasks, `[[`, "se"), recursive = FALSE))
}
ms <- read_multicov("multicov30__ms")
nm <- read_multicov("multicov30__nonms")
s_ms <- summarize_multicov(ms$est, ms$se, truth, strict = TRUE)
s_nm <- summarize_multicov(nm$est, nm$se, truth, strict = FALSE)
message("Replications: MS ", s_ms$nreps, ", non-MS ", s_nm$nreps)

long <- function(mat, value, method) {
  data.frame(mark = rep(paste0("v=", marks), each = nrow(mat)),
             covariate = rep(seq_len(nrow(mat)), times = length(marks)),
             value = as.vector(mat), stat = value, Method = method)
}
res <- rbind(long(s_ms$avgbias, "Average Bias", "MS"),
             long(s_ms$covprob, "Coverage Probability", "MS"),
             long(s_nm$avgbias, "Average Bias", "non MS"),
             long(s_nm$covprob, "Coverage Probability", "non MS"))
write.csv(res, file.path(RESULTS_DIR, "figure2_multicov30_summary.csv"), row.names = FALSE)

msr <- res[res$Method == "MS", ]
message(sprintf("MS average bias range: [%.3f, %.3f]; coverage range: [%.2f, %.2f]",
                min(msr$value[msr$stat == "Average Bias"]),
                max(msr$value[msr$stat == "Average Bias"]),
                min(msr$value[msr$stat == "Coverage Probability"]),
                max(msr$value[msr$stat == "Coverage Probability"])))

panel <- function(stat, ref) {
  ggplot(res[res$stat == stat, ]) +
    geom_boxplot(aes(x = factor(Method), y = value)) +
    facet_wrap(~mark) +
    geom_hline(yintercept = ref, linetype = "dashed") +
    theme_light() +
    theme(plot.title = element_text(size = 15, face = "bold", hjust = 0.5),
          axis.title = element_text(size = 13), axis.text = element_text(size = 12),
          strip.text = element_text(size = 13, face = "bold"),
          strip.background = element_rect(fill = "#404040")) +
    labs(x = "", y = stat, title = stat)
}
fig2 <- annotate_figure(
  ggarrange(panel("Average Bias", 0), panel("Coverage Probability", 0.95)),
  top = text_grob("Average Bias and Coverage Probability Comparisons \n for 30 Coefficient Estimates at Three Marks",
                  face = "bold", size = 16))
ggsave(file.path(RESULTS_DIR, "figure2_multicov30.jpg"), fig2, width = 9, height = 4, dpi = 400, bg = "white")
