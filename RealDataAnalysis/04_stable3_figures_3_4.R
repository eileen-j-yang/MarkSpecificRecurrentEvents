################################################################################
# Supplementary Table 3 (hazard ratios and 95% CIs of all covariates at the
# five dosages, and from the non-mark-specific model) and Figures 3 and 4
# (hazard ratios across dosages for selected covariates).
#
# Usage (from the RealDataAnalysis/ folder): Rscript 04_stable3_figures_3_4.R
# Requires the model results in output/ (02_fit_models.R).
################################################################################

source("realdata_setup.R")
suppressPackageStartupMessages({
  library(ggplot2)
  library(ggpubr)
})
dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)

cmap <- read.csv(COVARIATE_MAP, stringsAsFactors = FALSE)
cmap$variable_label <- unname(ifelse(is.na(covariate_labels[cmap$variable]), cmap$variable,
                                     covariate_labels[cmap$variable]))
res <- load_model_results()
ms <- merge(add_hr(res$ms), cmap, by.x = "covariate", by.y = "term", sort = FALSE)
nonms <- add_hr(res$nonms)

## ---------------------------------------------------------------------------
## Supplementary Table 3
## ---------------------------------------------------------------------------
stable3 <- data.frame(
  variable = ifelse(is.na(cmap$reference), cmap$variable_label,
                    sprintf("%s (ref=%s)", cmap$variable_label, cmap$reference)),
  level = ifelse(is.na(cmap$level), "", cmap$level),
  term = cmap$term, stringsAsFactors = FALSE)
for (d in doses) {
  r <- ms[ms$dose == d, ]
  r <- r[match(cmap$term, r$covariate), ]
  stable3[[paste0(d, " OMEs")]] <- format_hr_ci(r$HR, r$HR_lower, r$HR_upper)
}
nm <- nonms[match(cmap$term, nonms$covariate), ]
stable3[["Non-mark-specific"]] <- format_hr_ci(nm$HR, nm$HR_lower, nm$HR_upper)
write.csv(stable3, file.path(RESULTS_DIR, "stable3_hazard_ratios.csv"),
          row.names = FALSE)

## ---------------------------------------------------------------------------
## Figures 3 and 4
## ---------------------------------------------------------------------------
hr_plot <- function(variable, title, ylim, ybreaks, dodge = 0, width = 10,
                    legend = FALSE, levels_shown = NULL) {
  d <- ms[ms$variable == variable, ]
  if (!is.null(levels_shown)) d <- d[d$level %in% levels_shown, ]
  d$Group <- factor(d$level, levels = intersect(cmap$level[cmap$variable == variable], d$level))
  levels(d$Group) <- sub("^< ", "<", gsub(" to ", " - ", levels(d$Group)))  # "30 - <35"
  pos <- if (dodge > 0) position_dodge(width = dodge) else "identity"
  p <- ggplot(d, aes(x = dose, color = Group, shape = Group)) +
    geom_point(aes(y = HR), size = if (legend) 2.5 else 1.5, position = pos) +
    geom_errorbar(aes(ymin = HR_lower, ymax = HR_upper), width = width, position = pos) +
    geom_hline(yintercept = 1, linetype = "dashed") +
    scale_x_continuous(breaks = doses) +
    coord_cartesian(ylim = ylim) +
    scale_y_continuous(breaks = ybreaks) +
    theme_light() +
    labs(x = "Dosage (OMEs)", y = "Hazard Ratio") +
    ggtitle(title)
  if (legend) p + scale_shape_manual(values = c(16, 15, 17, 18, 10, 12))
  else p + scale_shape_manual(values = rep(16, nlevels(d$Group))) +
    theme(legend.position = "none")
}

race   <- hr_plot("RACE", "Black vs. White Patients\n(Ref = White)",
                  c(0.5, 1.5), c(0.5, 0.75, 1, 1.25, 1.5), levels_shown = "Black")
smoker <- hr_plot("smoker", "Smoker vs. Non-smoker Patients\n(Ref = Non-smoker)",
                  c(0.75, 2), c(0.75, 1, 1.25, 1.5, 1.75, 2))
bmi    <- hr_plot("BMI", "BMI Groups\n(Ref = 25 - <30)", c(0.5, 3), seq(0.5, 3, 0.5),
                  dodge = 30, width = 30, legend = TRUE)
cancer <- hr_plot("cancer", "Cancer vs. Non-cancer Patients\n(Ref = Non-cancer)",
                  c(0.5, 2.25), seq(0.5, 2.25, 0.25))
approach <- hr_plot("surgical_open", "Open vs. Minimally Invasive Surgery\n(Ref = Min. Invasive)",
                    c(0.75, 1.75), seq(0.75, 1.75, 0.25))
location <- hr_plot("flg_inpatient", "Inpatient vs. Outpatient Surgery\n(Ref = Outpatient)",
                    c(1, 5.5), 1:5)

fig3 <- annotate_figure(
  ggarrange(ggarrange(race, smoker, ncol = 2),
            ggarrange(NULL, bmi, NULL, ncol = 3, widths = c(1.5, 3.5, 1)), ncol = 1),
  top = text_grob("Hazard Ratios of Refill by Patient Characteristics across Dosages",
                  face = "bold", size = 14))
fig4 <- annotate_figure(
  ggarrange(ggarrange(cancer, approach, ncol = 2),
            ggarrange(NULL, location, NULL, ncol = 3, widths = c(1, 2, 1)), ncol = 1),
  top = text_grob("Hazard Ratios of Refill by Clinical/Surgical Characteristics across Dosages",
                  face = "bold", size = 14))

ggsave(file.path(RESULTS_DIR, "figure3_patient_characteristics.jpg"), fig3,
       width = 10, height = 7, dpi = 1200, bg = "white")
ggsave(file.path(RESULTS_DIR, "figure4_clinical_characteristics.jpg"), fig4,
       width = 10, height = 7, dpi = 1200, bg = "white")
