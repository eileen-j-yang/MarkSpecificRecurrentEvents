################################################################################
# Data generation for the simulation study (Section 4).
#
# Mark-specific hazard:  lambda(t, v | Z) = lambda0(t, v) exp(beta(v)' Z),
#                        lambda0(t, v) = exp(beta0 * v) (t + v).
# Gap times are drawn by inverse-transform sampling of the all-cause survival
# function S(t | Z) and marks by inverse-transform sampling of F(v | T, Z) (3).
# Within-subject dependence: S(T_i(j) | Z_i) = 1 - Phi(A_i + B_i(j)),
#   A_i ~ N(0, var_g), B_i(j) ~ N(0, 1 - var_g); marks analogously with var_m.
# Censoring time on the total time scale: C_i ~ Unif(0, tau_c).
#
# Output: one row per generated episode with columns
#   id, episode, <covariates>, Ci, Tij, TotTij, Vij, Deltaij, Xij, NumObsi, Si
################################################################################

suppressPackageStartupMessages({
  library(rootSolve)
  library(parallel)
})

proportion_all_censored <- function(data) {
  mean(tapply(data$NumObsi, data$id, function(x) x[1]) == 0)
}

## ---------------------------------------------------------------------------
## One covariate, linear beta(v) = beta1 + beta2 * v (closed-form S and F)
## ---------------------------------------------------------------------------

# Inverse of the all-cause survival function S(t | z).
rootfind_t <- function(z, survprob, beta0, beta1, beta2) {
  solve <- uniroot.all(function(t) exp(-((exp(beta1*z)*t*(-exp(beta0+beta2*z)+0.5*(beta0+beta2*z)*((t+2)*exp(beta0+beta2*z)-t)+1)) / ((beta0+beta2*z)^2))) - survprob,
                       lower = 0.0001, upper = 10000000000, tol = 1e-9)
  if (length(solve) < 1) 10000 else min(solve)
}

# Inverse of the conditional mark distribution F(v | t, z).
rootfind_v <- function(t, z, markprob, beta0, beta1, beta2) {
  solve <- uniroot.all(function(v) (1 - t*(beta0+beta2*z) + exp((beta0+beta2*z)*v)*((t+v)*(beta0+beta2*z)-1)) /
                         (1 - t*(beta0+beta2*z) + exp(beta0+beta2*z)*((t+1)*(beta0+beta2*z)-1)) - markprob,
                       lower = 0.000000001, upper = 1, tol = 1e-9)
  if (length(solve) < 1) NA else min(solve)
}

# The order of random draws per subject (A, B, A2, B2, C, Z) is that of the
# code used for the paper, so set.seed() reproduces the published datasets.
gen_linear_ms_data <- function(n, J, var_g, var_m, tau_c,
                               beta0 = 0.3, beta1, beta2,
                               covariate_type = "binary") {
  rows <- vector("list", n)
  for (i in 1:n) {
    Ai <- rnorm(n = 1, mean = 0, sd = sqrt(var_g))
    Bij <- rnorm(J, 0, sqrt(1 - var_g))
    STij <- 1 - pnorm(Ai + Bij)

    A2i <- rnorm(n = 1, mean = 0, sd = sqrt(var_m))
    B2ij <- rnorm(J, 0, sqrt(1 - var_m))
    FVij <- 1 - pnorm(A2i + B2ij)

    Ci <- runif(n = 1, min = 0, max = tau_c)
    Zi <- switch(covariate_type,
                 binary = rbinom(1, 1, 0.5),
                 continuous = runif(1, 0, 1),
                 stop("covariate_type must be 'binary' or 'continuous'"))

    Tij <- mapply(rootfind_t, Zi, STij, beta0, beta1, beta2)
    TotTij <- cumsum(Tij)
    Deltaij <- ifelse(TotTij <= Ci, 1, 0)
    Xij <- ifelse(TotTij <= Ci, Tij, Ci)
    Vij <- mapply(rootfind_v, Tij, Zi, FVij, beta0, beta1, beta2)

    rows[[i]] <- data.frame(id = i, episode = 1:J, Zi = Zi, Ci = Ci,
                            Tij = Tij, TotTij = TotTij, Vij = Vij,
                            Deltaij = Deltaij, Xij = Xij,
                            NumObsi = sum(Deltaij), Si = max(sum(Deltaij), 1))
  }
  do.call(rbind, rows)
}

## ---------------------------------------------------------------------------
## General beta(v) = alpha + gamma * f(v) with p covariates (numerical S and F)
## Used for the quadratic setting (f(v) = v^2) and the 30-covariate setting.
## ---------------------------------------------------------------------------

# Solve for (T_i(j), V_i(j)) of one subject given its uniforms and covariates.
.solve_subject_numeric <- function(STij, FVij, z, beta0, alpha, gamma, mark_fn) {
  a_z <- sum(alpha * z)
  g_z <- sum(gamma * z)
  ms_hazard <- function(t, v) (t + v) * exp(beta0 * v + a_z + g_z * mark_fn(v))
  ac_hazard <- Vectorize(function(t) integrate(function(v) ms_hazard(t, v), 0, 1)$value)
  ac_surv <- Vectorize(function(t) exp(-integrate(ac_hazard, 0, t)$value))
  mark_cdf <- Vectorize(function(t, v)
    integrate(function(x) ms_hazard(t, x), 0, v)$value / ac_hazard(t))

  Tij <- vapply(STij, function(u) {
    r <- uniroot.all(function(t) ac_surv(t) - u, lower = 0, upper = 100)
    if (length(r) != 1) stop("gap time root not unique/found")
    r
  }, numeric(1))
  Vij <- vapply(seq_along(FVij), function(j) {
    r <- uniroot.all(function(v) mark_cdf(Tij[j], v) - FVij[j], lower = 0, upper = 1)
    if (length(r) != 1) stop("mark root not unique/found")
    r
  }, numeric(1))
  list(Tij = Tij, Vij = Vij)
}

# alpha, gamma: length-p vectors; covariate_types: length-p vector of
# "binary" (Bern(0.5)) or "continuous" (Unif(0, 1)).
# All random numbers are drawn sequentially in the master process; only the
# deterministic root-finding is parallelized, so results are reproducible with
# set.seed() regardless of the number of cores.
gen_numeric_ms_data <- function(n, J, var_g, var_m, tau_c, beta0 = 0.3,
                                alpha, gamma, mark_fn, covariate_types,
                                num_cores = max(1, parallel::detectCores() - 1)) {
  p <- length(covariate_types)
  stopifnot(length(alpha) == p, length(gamma) == p)

  draws <- vector("list", n)
  for (i in 1:n) {
    STij <- 1 - pnorm(rnorm(1, 0, sqrt(var_g)) + rnorm(J, 0, sqrt(1 - var_g)))
    FVij <- 1 - pnorm(rnorm(1, 0, sqrt(var_m)) + rnorm(J, 0, sqrt(1 - var_m)))
    Ci <- runif(1, min = 0, max = tau_c)
    z <- vapply(covariate_types, function(type)
      switch(type, binary = rbinom(1, 1, 0.5), continuous = runif(1, 0, 1),
             stop("invalid covariate type")), numeric(1))
    draws[[i]] <- list(STij = STij, FVij = FVij, Ci = Ci, z = unname(z))
  }

  solve_i <- function(d) .solve_subject_numeric(d$STij, d$FVij, d$z, beta0,
                                                alpha, gamma, mark_fn)
  if (num_cores > 1 && .Platform$OS.type == "unix") {
    sol <- mclapply(draws, solve_i, mc.cores = num_cores)
  } else if (num_cores > 1) {
    cl <- makeCluster(num_cores)
    on.exit(stopCluster(cl), add = TRUE)
    clusterEvalQ(cl, library(rootSolve))
    clusterExport(cl, ".solve_subject_numeric", envir = environment())
    sol <- parLapply(cl, draws, solve_i)
  } else {
    sol <- lapply(draws, solve_i)
  }
  failed <- vapply(sol, inherits, logical(1), "try-error")
  if (any(failed)) stop("Root finding failed for subjects: ",
                        paste(which(failed), collapse = ", "))

  zname <- if (p == 1) "Zi" else paste0("Zi", 1:p)
  rows <- lapply(1:n, function(i) {
    d <- draws[[i]]
    Tij <- sol[[i]]$Tij
    TotTij <- cumsum(Tij)
    Deltaij <- ifelse(TotTij <= d$Ci, 1, 0)
    zmat <- matrix(d$z, nrow = J, ncol = p, byrow = TRUE,
                   dimnames = list(NULL, zname))
    data.frame(id = i, episode = 1:J, zmat, Ci = d$Ci, Tij = Tij,
               TotTij = TotTij, Vij = sol[[i]]$Vij, Deltaij = Deltaij,
               Xij = ifelse(TotTij <= d$Ci, Tij, d$Ci),
               NumObsi = sum(Deltaij), Si = max(sum(Deltaij), 1))
  })
  do.call(rbind, rows)
}
