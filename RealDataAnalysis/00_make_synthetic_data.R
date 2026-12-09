################################################################################
# Generate a SYNTHETIC data set in the format of opioid.rds, so that the whole
# data-application pipeline (01-04) can be run without access to the
# MSQC/MAPS data. It contains no patient records: covariates are drawn
# independently from the published marginal distributions (Supplementary
# Table 1), and refill gap times and dosages are simulated from a
# mark-specific proportional hazards model loosely calibrated to the summary
# statistics in Section 2. Results obtained from it are for illustration only
# and do not reproduce the paper.
#
# Usage (from the RealDataAnalysis/ folder):
#   Rscript 00_make_synthetic_data.R            # writes data/opioid_synthetic.rds
# The scripts 01-04 use this file by default.
# With this file, output and results go to output_synthetic/ and
# results_synthetic/ (see realdata_setup.R).
################################################################################

source("realdata_setup.R")   # marks, bandwidths, column names
set.seed(20240924)
n_complete <- 11492                       # subjects with complete covariates
n_missing <- 345                          # subjects with missing BMI (removed by
n <- n_complete + n_missing               #   the complete-case filter in 01)
dir.create("data", showWarnings = FALSE)

## ---------------------------------------------------------------------------
## Covariates: independent draws from the marginals of Supplementary Table 1
## (first level = reference level used in the models)
## ---------------------------------------------------------------------------
draw_factor <- function(levels, counts) {
  factor(sample(levels, n, replace = TRUE, prob = counts), levels = levels)
}
yes_no <- function(n_yes, N = 11492) draw_factor(c("No", "Yes"), c(N - n_yes, n_yes))
# Overdispersed counts with the published mean (SD)
draw_count <- function(mu, sd) {
  if (sd^2 > mu) rnbinom(n, mu = mu, size = mu^2 / (sd^2 - mu)) else rpois(n, mu)
}

generate_synthetic <- function() {
  cov <- data.frame(
    sex = draw_factor(c("Female", "Male"), c(6351, 5141)),
    RACE = draw_factor(c("White", "Black", "Asian", "Other"), c(10308, 1038, 99, 47)),
    AGE = draw_factor(c("55 to <65", "18 to <25", "25 to <35", "35 to <45", "45 to <55",
                        "65 to <75", "75+"), c(2557, 418, 1034, 1491, 2075, 2327, 1590)),
    BMI = draw_factor(c("25 to <30", "< 25", "30 to <35", "35 to <40", "40 to <45",
                        "45 to <50", "50+"), c(3686, 2717, 2585, 1398, 632, 274, 200)),
    ascites = yes_no(69), cancer = yes_no(954), chf = yes_no(56),
    chronic_condition = yes_no(285), copd = yes_no(552),
    diabetes = draw_factor(c("No diagnosis", "Non-insulin", "Insulin"), c(9941, 1064, 487)),
    dialysis = yes_no(60),
    functional_status = draw_factor(c("Independent", "Unknown", "Not Independent"),
                                    c(11252, 30, 210)),
    hypertension = yes_no(4821),
    preop_sepsis = draw_factor(c("No", "Sepsis", "Severe Sepsis"), c(10766, 493, 233)),
    sleep_apnea = yes_no(2672), smoker = yes_no(2105), ventilator = yes_no(46),
    cpt_code = draw_factor(
      c("Minor Hernia", "Abdominal Hernia", "Carotid Endarterectomy",
        "Creation, Re-siting, or Closure of Ileostomy or Colostomy",
        "Laparoscopic Anti-Reflux and Hiatal Hernia Surgery", "Laparoscopic Appendectomy",
        "Laparoscopic Cholecystectomy", "Laparoscopic Colectomy", "Laparoscopic Hysterectomy",
        "Open Appendectomy", "Open Cholecystectomy", "Open Colectomy",
        "Open Small Bowel Resection or Enterolysis", "Thyroidectomy",
        "Total Abdominal Hysterectomy", "Vaginal Hysterectomy", "Other"),
      c(2940, 481, 81, 109, 146, 1093, 2748, 564, 809, 81, 79, 594, 248, 250, 307, 468, 494)),
    surgical_priority = draw_factor(c("Elective", "Urgent/Emergent"), c(8164, 3328)),
    flg_inpatient = draw_factor(c("Outpatient", "Inpatient"), c(4922, 6570)),
    surgical_open = draw_factor(c("Min Invasive", "Open"), c(7578, 3914)),
    preop_benzo_fill = draw_count(0.38, 1.66),
    preop_benzo_pill = draw_count(21, 109),
    preop_benzo_special_count = draw_count(0.12, 0.39),
    preop_benzo_pharm_count = draw_count(0.12, 0.37),
    preop_benzo_prod_count = draw_count(0.11, 0.34),
    preop_benzo_rxlength_ave = draw_count(3, 11),
    preop_gaba_fill = draw_count(0.06, 0.5102),
    preop_gaba_pill = draw_count(6.7467, 61.2598),
    preop_gaba_special_count = draw_count(0.0267, 0.1868),
    preop_gaba_pharm_count = draw_count(0.0258, 0.1798),
    preop_gaba_prod_count = draw_count(0.0231, 0.1501),
    preop_gaba_rxlength_ave = draw_count(1.0728, 8.2557))

  # Missing BMI (removed by the complete-case filter)
  cov$BMI[sample(n, n_missing)] <- NA

  ## ---------------------------------------------------------------------------
  ## Refills: mark-specific hazard lambda(t, d | Z) = lambda0 * u_i * g(d) *
  ## exp(Z' beta(d)) on a grid of dosages d (OMEs), with a gamma frailty u_i.
  ## g: log-normal dosage distribution (median 112.5, mean ~454 OMEs),
  ## restricted to [1, 21600]. beta(d) varies linearly in the normalized
  ## square-root dosage u = sqrt(d / 21600), capped at u = 0.2 (850 OMEs).
  ## ---------------------------------------------------------------------------
  dose_grid <- sort(unique(c(round(exp(seq(log(1), log(21600), length.out = 400)), 1), 21600)))
  g <- diff(c(0, plnorm(dose_grid, meanlog = log(112.5), sdlog = 1.67)))
  g[length(g)] <- g[length(g)] + plnorm(21600, log(112.5), 1.67, lower.tail = FALSE)
  u <- pmin(sqrt(dose_grid / 21600), 0.2) / 0.2

  # Dosage-varying log hazard ratios (all other covariates: no effect)
  effects <- rbind(
    c(cov$RACE == "Black"),             c(cov$smoker == "Yes"),
    c(cov$cancer == "Yes"),             c(cov$flg_inpatient == "Inpatient"),
    c(cov$surgical_open == "Open"),     c(cov$BMI %in% "50+"))
  alpha <- c(0.2, 0.0, -0.2, 1.4, -0.1, -0.4)        # log HR at the lowest dosage
  gamma <- c(-0.4, 0.6, 0.8, -0.4, 0.3, 1.2)         # change up to 850 OMEs
  lin_pred <- crossprod(effects * 1, matrix(alpha, ncol = 1) %*% rep(1, length(u)) +
                          matrix(gamma, ncol = 1) %*% u)  # n x grid

  lambda0 <- 0.0011                                  # per day
  frailty <- rgamma(n, shape = 0.5, rate = 0.5)      # mean 1, variance 2
  follow_up <- runif(n, 30, 1095)                    # days of follow-up after surgery

  rows <- vector("list", n)
  for (i in seq_len(n)) {
    rate_d <- g * exp(lin_pred[i, ])
    total <- lambda0 * frailty[i] * sum(rate_d)
    gaps <- numeric(0)
    repeat {                                          # gap times until end of follow-up
      gaps <- c(gaps, ceiling(rexp(1, total)))
      if (sum(gaps) > follow_up[i]) break
    }
    J <- length(gaps)
    tot <- cumsum(gaps)
    delta <- as.numeric(tot <= follow_up[i])
    x <- ifelse(delta == 1, gaps, ceiling(follow_up[i]) - c(0, tot)[J])
    ome <- dose_grid[sample.int(length(dose_grid), J, replace = TRUE, prob = rate_d)]
    rows[[i]] <- data.frame(id = i, SeqNum = seq_len(J), episode = seq_len(J),
                            t.start = c(0, tot)[seq_len(J)], t.stop = c(0, tot)[seq_len(J)] + x,
                            Event = delta, Tij = gaps, TotTij = tot, Ci = ceiling(follow_up[i]),
                            Xij = x, Deltaij = delta, NumObsi = sum(delta),
                            Si = max(sum(delta), 1), ome = ome)
  }
  gt <- do.call(rbind, rows)
  gt$sqome <- sqrt(gt$ome)
  gt$Vij <- (gt$ome - min(gt$ome)) / (max(gt$ome) - min(gt$ome))   # unused columns kept
  gt$Vij_nosqrt <- gt$Vij                                          # for format compatibility
  cov$id <- seq_len(n)
  synthetic <- merge(gt, cov, by = "id", sort = FALSE)
  synthetic <- synthetic[order(synthetic$id, synthetic$SeqNum), ]
  rownames(synthetic) <- NULL
  synthetic
}

## ---------------------------------------------------------------------------
## Every covariate level must occur among the observed refills within each
## bandwidth window (at least `min_events` times), otherwise its coefficient
## is not estimable at that dosage. Data sets that fail are redrawn (the
## random-number stream continues, so the result is still reproducible).
## ---------------------------------------------------------------------------
estimable <- function(synthetic, min_events = 3) {
  cc <- na.omit(synthetic)
  sq <- sqrt(cc$ome)
  v <- (sq - min(sq)) / (max(sq) - min(sq))
  covars <- setdiff(names(cc), structure_cols)
  X <- model.matrix(~ ., cc[, covars])[, -1]
  binary <- apply(X, 2, function(x) all(x %in% c(0, 1)))
  all(sapply(seq_along(marks), function(m) {
    w <- cc$Deltaij == 1 & abs(v - marks[m]) < hlist[m]
    k <- colSums(X[w, binary, drop = FALSE])
    all(k >= min_events & k <= sum(w) - min_events)
  }))
}

attempt <- 1
repeat {
  synthetic <- generate_synthetic()
  if (estimable(synthetic)) break
  attempt <- attempt + 1
}

saveRDS(synthetic, "data/opioid_synthetic.rds")
message(sprintf("Draws needed: %d", attempt))
message(sprintf("Synthetic data: %d subjects, %d records, mean %.2f refills per subject, median observed gap %.0f days",
                n, nrow(synthetic), sum(synthetic$Deltaij) / n,
                median(synthetic$Xij[synthetic$Deltaij == 1])))
message(sprintf("Dosage: median %.1f, mean %.1f, %.0f%% <= 850 OMEs, max %.0f",
                median(synthetic$ome), mean(synthetic$ome),
                100 * mean(synthetic$ome <= 850), max(synthetic$ome)))
