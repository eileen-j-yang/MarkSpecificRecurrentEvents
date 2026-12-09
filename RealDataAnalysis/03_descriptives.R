################################################################################
# Descriptive results of the data application:
#   * summary statistics quoted in Section 2;
#   * Supplementary Table 1 (patient characteristics);
#   * Supplementary Table 2 (dosages, marks, bandwidths, captured refills);
#   * Supplementary Figures 6 and 7 (histograms of dosages and of marks,
#     0-850 OMEs).
#
# Usage (from the RealDataAnalysis/ folder): Rscript 03_descriptives.R
# Requires output/opioid_analysis_data.rds (01_prepare_data.R).
################################################################################

source("realdata_setup.R")
suppressPackageStartupMessages({
  library(ggplot2)
  library(gtsummary)
})
dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)

ad <- readRDS(analysis_data_file())
dat <- ad$model_data          # analytical data (complete cases)
cc <- ad$cc

## ---------------------------------------------------------------------------
## Section 2: summary statistics
## ---------------------------------------------------------------------------
per_subject <- do.call(rbind, lapply(split(dat, dat$id), function(d)
  data.frame(n_periods = max(d$SeqNum), n_events = sum(d$Deltaij))))
q <- function(x) quantile(x, c(0.25, 0.5, 0.75))
gap_q <- q(dat$Xij)
ome_q <- q(dat$ome)
section2 <- data.frame(
  statistic = c("Patients", "Refill periods (records)", "Observed refills",
                "Average number of refill events per patient",
                "Gap time: median", "Gap time: Q1", "Gap time: Q3",
                "Dosage: mean (OMEs)", "Dosage: median", "Dosage: Q1", "Dosage: Q3",
                "Dosage: maximum", "Proportion of dosages in 0-850 OMEs"),
  value = c(length(unique(dat$id)), nrow(dat), sum(dat$Deltaij),
            mean(per_subject$n_events),
            gap_q[2], gap_q[1], gap_q[3],
            mean(dat$ome), ome_q[2], ome_q[1], ome_q[3], max(dat$ome),
            mean(dat$ome <= 850)))
section2$value <- round(section2$value, 3)
write.csv(section2, file.path(RESULTS_DIR, "section2_summary_statistics.csv"), row.names = FALSE)
print(section2, row.names = FALSE)

## ---------------------------------------------------------------------------
## Supplementary Table 1: characteristics at the first record of each patient
## ---------------------------------------------------------------------------
first_rec <- cc[order(cc$id, cc$SeqNum), ]
first_rec <- first_rec[!duplicated(first_rec$id), ad$covar_cols]
lab <- as.list(covariate_labels[intersect(names(covariate_labels), ad$covar_cols)])
count_vars <- intersect(c("preop_benzo_pharm_count", "preop_gaba_pharm_count",
                          "preop_benzo_special_count", "preop_gaba_special_count",
                          "preop_benzo_prod_count", "preop_gaba_prod_count"),
                        ad$covar_cols)
stable1 <- tbl_summary(first_rec, label = lab,
                       statistic = list(all_continuous() ~ "{mean} ({sd})",
                                        all_categorical() ~ "{n} ({p}%)"),
                       type = setNames(as.list(rep("continuous", length(count_vars))),
                                       count_vars))
write.csv(tibble::as_tibble(stable1), file.path(RESULTS_DIR, "stable1_descriptives.csv"),
          row.names = FALSE)

## ---------------------------------------------------------------------------
## Supplementary Table 2: dosage, mark, bandwidth, bandwidth range in OMEs and
## number of captured refill events
## ---------------------------------------------------------------------------
lo <- mark_to_dose(marks - hlist, ad$ome_range)
hi <- mark_to_dose(marks + hlist, ad$ome_range)
stable2 <- data.frame(
  dose = paste(doses, "OMEs"),
  mark_bandwidth = sprintf("%.3f; h = %.2f", marks, hlist),
  range_ome = sprintf("%.3f-%.3f OMEs", lo, hi),
  captured_refill_events = sapply(seq_along(doses), function(m)
    sum(dat$ome > lo[m] & dat$ome < hi[m])))
write.csv(stable2, file.path(RESULTS_DIR, "stable2_bandwidths.csv"), row.names = FALSE)
print(stable2, row.names = FALSE)

## ---------------------------------------------------------------------------
## Supplementary Figures 6 and 7: dosages between 0 and 850 OMEs
## ---------------------------------------------------------------------------
d850 <- dat[dat$ome <= 850, ]
hist_theme <- theme_light(base_size = 13) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5),
        plot.subtitle = element_text(hjust = 0.5),
        panel.grid.minor = element_blank(), panel.grid.major.x = element_blank())

sfig6 <- ggplot(d850, aes(x = ome)) +
  geom_histogram(breaks = seq(0, 850, length.out = 14), color = "white", linewidth = 0.3) +
  labs(title = "Distribution of Dosages between 0-850 OMEs", x = "Dosages", y = "Frequency") +
  hist_theme
ggsave(file.path(RESULTS_DIR, "sfig6_dosage_histogram.png"), sfig6,
       width = 8, height = 5, dpi = 300, bg = "white")

sfig7 <- ggplot(d850, aes(x = Vij)) +
  geom_histogram(breaks = seq(0, 0.2, by = 0.01), color = "white", linewidth = 0.3) +
  labs(title = "Distribution of Marks",
       subtitle = "(Square root-transformed, then normalized Dosages between 0-850 OMEs)",
       x = "Marks", y = "Frequency") +
  hist_theme
ggsave(file.path(RESULTS_DIR, "sfig7_mark_histogram.png"), sfig7,
       width = 8, height = 5, dpi = 300, bg = "white")
