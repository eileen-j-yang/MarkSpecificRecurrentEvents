################################################################################
# Mark-specific proportional hazards model for recurrent gap times:
# estimation, sandwich variance, and bandwidth selection.
#
# Yang, Zeng, Bicket and Li. "A new class of mark-specific proportional hazards
# models for recurrent events: application to opioid refills among
# post-surgical patients." Annals of Applied Statistics.
#
# Input data: one row per gap time (episode), sorted so that all rows of a
# subject are contiguous, with columns
#   id       subject identifier
#   episode  episode index j = 1, 2, ...
#   Xij      observed gap time (T_i(j) if observed, censoring time otherwise)
#   Deltaij  1 if the gap time is observed, 0 if censored
#   Vij      mark value, rescaled to [0, 1]
#   NumObsi  M_i, number of observed events of subject i
#   Si       R_i = max(M_i, 1); omega_i = 1 / Si is the subject-level weight
#   <covars> covariates (time-independent)
################################################################################

suppressPackageStartupMessages({
  library(survival)
})

## ---------------------------------------------------------------------------
## Data processing (Section 3.2)
## ---------------------------------------------------------------------------

# Analytical data: keep all observed gap times and, for subjects with no
# observed event, their single censored first gap time. Censored last gap
# times of subjects with >= 1 observed event are dropped.
prepare_gap_data <- function(data) {
  keep <- data$Deltaij == 1 | (data$episode == 1 & data$NumObsi == 0)
  data[keep, , drop = FALSE]
}

# Epanechnikov kernel K_h(v - mark) = 3 / (4h) * (1 - ((v - mark) / h)^2)
# on |v - mark| < h.
epanechnikov_kernel <- function(v, mark, h) {
  ifelse(abs(v - mark) < h, 3 / (4 * h) * (1 - ((v - mark) / h)^2), 0)
}

# Delta_ij * K_h(V_ij - v): kernel weight of each observed event. Censored
# rows get weight 0 (their mark is not observed).
event_kernel_weight <- function(adat, mark, h) {
  ifelse(adat$Deltaij == 1 & abs(adat$Vij - mark) < h,
         epanechnikov_kernel(adat$Vij, mark, h), 0)
}

## ---------------------------------------------------------------------------
## Pseudo-score, pseudo-information and sandwich variance at a given beta
## (equations (5) and (6) and Section 3.3)
## ---------------------------------------------------------------------------
#
# Z   n x p covariate matrix (analytical data rows)
# X   observed gap times
# w   subject-level weights omega_i = 1 / R_i
# dk  Delta_ij * K_h(V_ij - v)
# id  subject ids
#
# Sandwich variance (Section 3.3): InvInfo %*% Lambda_hat %*% InvInfo, where
# Lambda_hat sums, over subjects, the outer product of the subject's
# pseudo-score residuals integrated against the estimated martingale dM_hat
# (observed-event term minus the Breslow compensator term).
#
# Only rows with dk != 0 contribute to the score and information, so risk-set
# sums are computed only at those event times.
ms_score_info <- function(Z, X, w, dk, id, beta) {
  n <- nrow(Z)
  p <- ncol(Z)
  expbz <- as.vector(exp(Z %*% beta))
  ev <- which(dk != 0)

  S0 <- numeric(n)
  S1 <- matrix(0, nrow = n, ncol = p)
  S2 <- vector("list", n)
  comp <- matrix(0, nrow = n, ncol = p)   # Breslow compensator terms

  for (k in ev) {
    atrisk <- which(X >= X[k])
    Zsub <- Z[atrisk, , drop = FALSE]
    wexp <- w[atrisk] * expbz[atrisk]
    S0[k] <- sum(wexp)
    S1[k, ] <- colSums(wexp * Zsub)
    S2[[k]] <- t(Zsub) %*% (wexp * Zsub)
    Ebar_k <- S1[k, ] / S0[k]
    a_k <- w[k] * dk[k] / S0[k]
    comp[atrisk, ] <- comp[atrisk, , drop = FALSE] +
      a_k * wexp * sweep(Zsub, 2, Ebar_k)
  }

  # Episode-level pseudo-score contributions and total pseudo-score (5)
  U_rows <- matrix(0, nrow = n, ncol = p)
  U_rows[ev, ] <- (w[ev] * dk[ev]) * (Z[ev, , drop = FALSE] -
                                        S1[ev, , drop = FALSE] / S0[ev])
  U <- colSums(U_rows)

  # Pseudo-information F1 = -(second derivative (6))
  F1 <- matrix(0, p, p)
  for (k in ev) {
    F1 <- F1 + w[k] * dk[k] *
      (S2[[k]] / S0[k] - ((S1[k, ] %*% t(S1[k, ]) / S0[k]^2)))
  }
  InvInfo <- solve(F1)

  # Meat: Lambda_hat = sum_i (int (Z_i - Ebar) dM_hat_i)(int (Z_i - Ebar) dM_hat_i)'
  U_subject <- rowsum(U_rows - comp, id, reorder = FALSE)
  Meat <- crossprod(U_subject)

  Var <- InvInfo %*% Meat %*% InvInfo

  list(U = U, InvInfo = InvInfo, Var = Var, F1 = F1, Meat = Meat,
       n_events_in_window = length(ev))
}

## ---------------------------------------------------------------------------
## Model fitting
## ---------------------------------------------------------------------------

# Newton-Raphson for beta_hat(v) at one mark and bandwidth. The returned
# variance is evaluated at the beta of the final iteration's start (as in the
# code used for the paper; the difference is below the convergence tolerance).
fit_ms_one_mark <- function(data, covars, mark, h,
                            tol = 1e-4, max_iter = 25) {
  adat <- prepare_gap_data(data)
  Z <- as.matrix(as.data.frame(adat)[, covars, drop = FALSE])
  X <- adat$Xij
  w <- 1 / adat$Si
  dk <- event_kernel_weight(adat, mark, h)
  id <- adat$id

  p <- length(covars)
  beta <- matrix(0, nrow = p, ncol = 1)
  diff <- tol + 1
  ite <- 0
  while (ite < max_iter && diff > tol) {
    est <- ms_score_info(Z, X, w, dk, id, beta)
    newbeta <- beta + est$InvInfo %*% est$U
    diff <- sqrt(sum(as.vector(newbeta - beta)^2))
    beta <- newbeta
    ite <- ite + 1
  }

  list(beta = as.vector(beta), vcov = est$Var, se = sqrt(diag(est$Var)),
       iterations = ite, converged = diff <= tol,
       n_events_in_window = est$n_events_in_window)
}

# Fit the mark-specific model at several marks, with bandwidth h[m] at
# marks[m]. Returns a long results table plus p x M estimate/SE matrices.
fit_ms_recurrent <- function(data, covars, marks, h,
                             tol = 1e-4, max_iter = 25, level = 0.95) {
  if (length(h) == 1) h <- rep(h, length(marks))
  stopifnot(length(h) == length(marks))
  z <- qnorm(1 - (1 - level) / 2)

  fits <- lapply(seq_along(marks), function(m) {
    fit_ms_one_mark(data, covars, marks[m], h[m],
                    tol = tol, max_iter = max_iter)
  })

  results <- do.call(rbind, lapply(seq_along(marks), function(m) {
    f <- fits[[m]]
    data.frame(mark = marks[m], h = h[m], covariate = covars,
               beta = f$beta, se = f$se,
               lower = f$beta - z * f$se, upper = f$beta + z * f$se,
               HR = exp(f$beta),
               HR_lower = exp(f$beta - z * f$se),
               HR_upper = exp(f$beta + z * f$se),
               n_events_in_window = f$n_events_in_window,
               converged = f$converged,
               row.names = NULL, stringsAsFactors = FALSE)
  }))

  est <- sapply(fits, `[[`, "beta")
  se <- sapply(fits, `[[`, "se")
  dim(est) <- dim(se) <- c(length(covars), length(marks))
  dimnames(est) <- dimnames(se) <- list(covars, as.character(marks))

  list(results = results, est = est, se = se,
       vcov = lapply(fits, `[[`, "vcov"))
}

# Non-mark-specific comparison model (Huang and Chen, 2003; Luo and Huang,
# 2011; Darlington and Dixon, 2013): weighted Cox model on the analytical data
# with weights 1 / R_i and robust (cluster) variance.
fit_nonms_recurrent <- function(data, covars, level = 0.95) {
  adat <- prepare_gap_data(data)
  adat$weights <- 1 / adat$Si
  fml <- reformulate(c(covars, "cluster(id)"), "Surv(Xij, Deltaij)")
  fit <- coxph(fml, weights = weights, data = adat)
  z <- qnorm(1 - (1 - level) / 2)
  beta <- fit$coefficients
  se <- sqrt(diag(fit$var))
  list(fit = fit,
       results = data.frame(covariate = names(beta), beta = beta, se = se,
                            lower = beta - z * se, upper = beta + z * se,
                            HR = exp(beta), HR_lower = exp(beta - z * se),
                            HR_upper = exp(beta + z * se),
                            row.names = NULL, stringsAsFactors = FALSE))
}

## ---------------------------------------------------------------------------
## Data-adaptive bandwidth selection (Section 3.4; Cao, Zeng and Fine, 2015)
## ---------------------------------------------------------------------------

# beta_hat_h(v) for every h in hrange (single covariate).
ms_beta_across_h <- function(data, covars, mark, hrange) {
  sapply(hrange, function(h) fit_ms_one_mark(data, covars, mark, h)$beta)
}

# MSE_h(v) = C_hat(v)^2 h^4 + V_hat_h(v) for each candidate h at one mark.
# Uses the random number generator once (random half-split of subjects).
bandwidth_mse <- function(data, covars, mark, hrange) {
  if (length(covars) != 1)
    stop("Bandwidth selection is implemented for a single covariate.")

  # C_hat(v): slope from regressing beta_hat_h(v) on h^2 (full data)
  beta_h <- ms_beta_across_h(data, covars, mark, hrange)
  hsq <- hrange^2
  c_hat <- coef(lm(beta_h ~ hsq))[2]

  # V_hat_h(v): random split of subjects into two halves
  unique_id <- unique(data$id)
  sub1_ind <- sample(unique_id, size = length(unique_id) / 2)
  beta_h1 <- ms_beta_across_h(data[data$id %in% sub1_ind, , drop = FALSE],
                              covars, mark, hrange)
  beta_h2 <- ms_beta_across_h(data[!(data$id %in% sub1_ind), , drop = FALSE],
                              covars, mark, hrange)
  v_hat <- (beta_h1 - beta_h2)^2 / 4

  data.frame(h = hrange, MSE = c_hat^2 * hrange^4 + v_hat)
}

# Uniform optimal bandwidth: minimizes IMSE = average of MSE_h(v) over marks.
select_uniform_bandwidth <- function(data, covars, marks, hrange) {
  MSE_sum <- rep(0, length(hrange))
  for (m in seq_along(marks)) {
    MSE_sum <- MSE_sum + bandwidth_mse(data, covars, marks[m], hrange)$MSE
  }
  IMSE <- MSE_sum / length(marks)
  list(h = hrange[IMSE == min(IMSE)][1],
       IMSE = data.frame(h = hrange, IMSE = IMSE))
}

# Number of observed events within the bandwidth of a mark, used to choose
# mark-specific (manual) bandwidths.
n_events_in_window <- function(data, mark, h) {
  adat <- prepare_gap_data(data)
  sum(adat$Deltaij == 1 & abs(adat$Vij - mark) < h, na.rm = TRUE)
}
