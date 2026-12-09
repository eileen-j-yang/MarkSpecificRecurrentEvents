################################################################################
# Simulation drivers, MWCR comparison, and summaries of simulation output.
# Requires msr_estimation.R.
################################################################################

## ---------------------------------------------------------------------------
## Fitting a list of simulated datasets (one cluster task)
## ---------------------------------------------------------------------------

# Mark-specific model on each dataset. bandwidth = "manual" uses h[m] at
# marks[m]; bandwidth = "uniform" selects one h per dataset by minimizing the
# IMSE over hrange (uses the RNG; see select_uniform_bandwidth()).
# Returns reps x M matrices of estimates, SEs and bandwidths (for one
# covariate) or lists of p x M matrices (several covariates).
sim_fit_ms <- function(datalist, covars, marks, bandwidth = c("manual", "uniform"),
                       h = NULL, hrange = NULL) {
  bandwidth <- match.arg(bandwidth)
  start <- Sys.time()
  fits <- lapply(datalist, function(d) {
    hr <- if (bandwidth == "uniform") {
      rep(select_uniform_bandwidth(d, covars, marks, hrange)$h, length(marks))
    } else h
    f <- fit_ms_recurrent(d, covars, marks, hr)
    list(est = f$est, se = f$se, h = hr)
  })
  collect_fits(fits, covars, marks, start)
}

# Non-mark-specific comparison model on each dataset (same estimate at every
# mark, since it does not depend on the mark).
sim_fit_nonms <- function(datalist, covars, marks) {
  start <- Sys.time()
  fits <- lapply(datalist, function(d) {
    r <- fit_nonms_recurrent(d, covars)$results
    M <- length(marks)
    list(est = matrix(r$beta, nrow = length(covars), ncol = M),
         se = matrix(r$se, nrow = length(covars), ncol = M),
         h = rep(NA_real_, M))
  })
  collect_fits(fits, covars, marks, start)
}

collect_fits <- function(fits, covars, marks, start) {
  out <- if (length(covars) == 1) {
    list(est = do.call(rbind, lapply(fits, function(f) f$est[1, ])),
         se = do.call(rbind, lapply(fits, function(f) f$se[1, ])),
         h = do.call(rbind, lapply(fits, `[[`, "h")))
  } else {
    list(est = lapply(fits, `[[`, "est"), se = lapply(fits, `[[`, "se"),
         h = do.call(rbind, lapply(fits, `[[`, "h")))
  }
  if (is.matrix(out$est)) colnames(out$est) <- colnames(out$se) <- marks
  colnames(out$h) <- marks
  c(out, list(covars = covars, marks = marks, runtime = Sys.time() - start))
}

## ---------------------------------------------------------------------------
## Modified within-cluster resampling (Luo and Huang, 2011) combined with the
## univariate mark-specific model (Sun, Gilbert and McKeague, 2009), Section 4.4
## ---------------------------------------------------------------------------

# One episode per subject is resampled (from the analytical data); the
# mark-specific model is fitted to each resample (sandwich variance); the
# resample estimates are averaged, and the variance is the average
# within-resample variance minus the between-resample variance.
# Resample b uses set.seed(123 + b), as in the code used for the paper.
fit_mwcr <- function(data, covar, mark, h, resamples = 1000) {
  adat <- prepare_gap_data(data)
  res <- t(sapply(seq_len(resamples), function(b) {
    set.seed(123 + b)
    sdat <- dplyr::ungroup(dplyr::slice_sample(dplyr::group_by(adat, id), n = 1))
    f <- fit_ms_one_mark(as.data.frame(sdat), covar, mark, h)
    c(est = unname(f$beta), var = unname(f$se)^2)
  }))
  est <- mean(res[, "est"])
  var <- mean(res[, "var"]) - sum((res[, "est"] - est)^2) / (resamples - 1)
  list(est = est, se = sqrt(var), resample_est = res[, "est"])
}

## ---------------------------------------------------------------------------
## Reading task output (new format, or the format written by the original
## cluster scripts) and summarizing across replications
## ---------------------------------------------------------------------------

# Normalize one task file to list(est, se, h) with reps x M matrices
# (one covariate) or lists of p x M matrices (several covariates).
read_task <- function(file) {
  x <- readRDS(file)
  has <- function(name) !is.null(x[[name, exact = TRUE]])
  as_mat <- function(df) as.matrix(df)
  if (has("est")) return(x)                                    # new format
  if (has("msbeta_se2_df")) {                                  # MS, 1 covariate
    hdf <- if (has("manual_h_df")) x$manual_h_df else x$unif_opt_h_df
    return(list(est = as_mat(x$msbeta_est_df), se = as_mat(x$msbeta_se2_df),
                h = as_mat(hdf)))
  }
  if (has("msbeta_se_df")) {                                   # non-MS, 1 covariate
    return(list(est = as_mat(x$msbeta_est_df), se = as_mat(x$msbeta_se_df)))
  }
  if (has("est_mc")) {                                         # MS, 30 covariates
    return(list(est = list(x$est_mc), se = list(x$se_mc)))
  }
  if (has("msbeta_est_list")) {                                # non-MS, 30 covariates
    return(list(est = list(x$msbeta_est_list), se = list(x$msbeta_se_list)))
  }
  stop("Unrecognized task output: ", file)
}

# Combine the one-covariate task files of one simulation setting.
read_tasks_onecov <- function(files) {
  tasks <- lapply(files, read_task)
  list(est = do.call(rbind, lapply(tasks, `[[`, "est")),
       se = do.call(rbind, lapply(tasks, `[[`, "se")))
}

# 95% Wald interval coverage. strict = TRUE: lower < beta < upper (as used
# for the mark-specific model); strict = FALSE: lower <= beta <= upper (as
# used for the non-mark-specific model). The two differ only on ties.
covers <- function(est, se, truth, strict = TRUE) {
  lb <- est - qnorm(0.975) * se
  ub <- est + qnorm(0.975) * se
  if (strict) (truth > lb & truth < ub) * 1 else (truth >= lb & truth <= ub) * 1
}

# Average estimate, bias, SE, empirical SD and coverage at each mark across
# replications (reps x M matrices; truebeta of length M).
summarize_onecov <- function(est, se, marks, truebeta, strict = TRUE) {
  truth <- matrix(truebeta, nrow(est), ncol(est), byrow = TRUE)
  data.frame(mark = marks, truebeta = truebeta,
             avgbetahat = colMeans(est, na.rm = TRUE),
             avgbias = colMeans(est - truth, na.rm = TRUE),
             avgSEhat = colMeans(se, na.rm = TRUE),
             empiricalSD = apply(est, 2, sd, na.rm = TRUE),
             covprob = colMeans(covers(est, se, truth, strict), na.rm = TRUE),
             nreps = colSums(!is.na(est)), row.names = NULL)
}

# Average bias and coverage of each coefficient at each mark across
# replications (lists of p x M matrices; truebeta p x M).
summarize_multicov <- function(est_list, se_list, truebeta, strict = TRUE) {
  R <- length(est_list)
  bias <- Reduce(`+`, lapply(est_list, function(e) e - truebeta)) / R
  cov <- Reduce(`+`, Map(function(e, s) covers(e, s, truebeta, strict),
                         est_list, se_list)) / R
  list(avgbias = bias, covprob = cov, nreps = R)
}

## ---------------------------------------------------------------------------
## Plot helpers (Supplementary Figures 1-5)
## ---------------------------------------------------------------------------

method_colors <- c("MS (uniform h)" = "#f04546", "MS (mark-specific h)" = "#3591d1",
                   "non MS" = "#D16200")
method_shapes <- c("MS (uniform h)" = 16, "MS (mark-specific h)" = 16, "non MS" = 9)

# res: data frame with mark, truebeta, avgbetahat, covprob, Method and an
# optional facet column.
plot_est_cov <- function(res, title, facet = NULL, est_breaks = waiver()) {
  base <- function(p) {
    p <- p + theme_light() + theme(legend.position = "bottom") +
      scale_color_manual(name = "Method", values = method_colors) +
      scale_shape_manual(name = "Method", values = method_shapes) +
      scale_x_continuous(breaks = seq(0.1, 0.9, 0.1)) + labs(x = "Mark")
    if (!is.null(facet)) {
      p <- p + facet_grid(reformulate(facet)) +
        theme(strip.background = element_rect(fill = "#404040"),
              strip.text = element_text(face = "bold"))
    }
    p
  }
  est_plot <- base(ggplot(res) +
    geom_line(aes(x = mark, y = avgbetahat, color = Method)) +
    geom_point(aes(x = mark, y = avgbetahat, color = Method, shape = Method), size = 2) +
    geom_line(aes(x = mark, y = truebeta, linetype = "Truth/Target")) +
    scale_linetype_manual(name = "Truth", values = c("Truth/Target" = "dashed")) +
    scale_y_continuous(breaks = est_breaks) +
    labs(y = "Betahat(v)", title = "Average Betahat(v) across Marks"))
  cov_plot <- base(ggplot(res) +
    geom_line(aes(x = mark, y = covprob, color = Method)) +
    geom_point(aes(x = mark, y = covprob, color = Method, shape = Method), size = 2) +
    geom_hline(yintercept = 0.95, linetype = "dashed") +
    scale_y_continuous(breaks = seq(0, 1, 0.1), limits = c(0, 1)) +
    labs(y = "Coverage Probability", title = "Coverage Probability across Marks"))
  arranged <- if (is.null(facet)) {
    ggarrange(est_plot, cov_plot, ncol = 2, nrow = 1, common.legend = TRUE, legend = "bottom")
  } else {
    ggarrange(est_plot, cov_plot, ncol = 1, nrow = 2, common.legend = TRUE, legend = "bottom")
  }
  annotate_figure(arranged, top = text_grob(title, face = "bold", size = 16))
}
