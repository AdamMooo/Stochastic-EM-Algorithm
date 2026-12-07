# =============================================================================
# Dataset generation for cure rate models (paper §5, step 1).
# Single group, no covariates. Generates observed times Y_i and event
# indicators delta_i for both the Bernoulli and Poisson models.
#
# The two models differ in how M_i (the number of competing causes) is
# generated:
#   Bernoulli: M_i ~ Bernoulli(1 - p0)  =>  M_i is 0 or 1
#   Poisson:   M_i ~ Poisson(eta)        =>  M_i = 0, 1, 2, 3, ...
#
# If M_i = 0 the subject is cured (W_i = Inf, never experiences the event).
# If M_i >= 1 each cause j has an independent GG lifetime W_ij.
#   Bernoulli: only one cause, so W_i = W_i1.
#   Poisson:   W_i = min(W_i1, ..., W_iM_i)  — the FIRST cause to activate.
# =============================================================================
source("R/models.R")


# -----------------------------------------------------------------------------
# rgg: draw n random samples from a Generalized Gamma distribution.
#
# Uses the gamma-transform method (Balakrishnan & Pal 2015):
#   1. Draw Z ~ Gamma(shape = 1/q^2, rate = 1)
#   2. Transform: W = (Z * q^2)^(sigma/q) / lambda
#
# When q = 0 (lognormal limit):
#   W = exp(sigma * Z_std) / lambda,  where Z_std ~ N(0,1)
#
# Paper eqs. (5)-(6).
# -----------------------------------------------------------------------------
rgg <- function(n, q, sigma, lambda) {
  if (q == 0) {
    exp(sigma * rnorm(n)) / lambda
  } else {
    z <- rgamma(n, shape = 1 / q^2, rate = 1)
    (z * q^2)^(sigma / q) / lambda
  }
}


# -----------------------------------------------------------------------------
# solve_gamma: find the exponential censoring rate gamma that achieves a
# target overall censoring proportion.
#
# The idea: censoring times C_i ~ Exp(gamma). A subject is censored when
# C_i < W_i. The probability of being censored is:
#
#   P(censored) = integral_0^Inf  Sp(w) * gamma * exp(-gamma * w) dw
#
# where Sp(w) is the population survival function (accounting for cured
# subjects). This differs between models:
#
#   Bernoulli: Sp(w) = p0 + (1 - p0) * S_GG(w)       [paper eq. (8)]
#   Poisson:   Sp(w) = exp(-eta * (1 - S_GG(w)))      [paper eq. (10)]
#              where eta = -log(p0)
#
# We numerically solve for the gamma that makes P(censored) = target_cens,
# using uniroot (bisection).
# -----------------------------------------------------------------------------
solve_gamma <- function(target_cens, p0, q, sigma, lambda, model = "bernoulli") {
  if (target_cens <= p0) stop("target censoring must exceed cure rate p0")

  eta <- if (model == "bernoulli") 1 - p0 else -log(p0)

  objective <- function(gam) {
    integrand <- function(w) {
      S_gg <- gg_surv(w, q, sigma, lambda)
      Sp_w <- if (model == "bernoulli") {
        p0 + (1 - p0) * S_gg                # eq. (8)
      } else {
        exp(-eta * (1 - S_gg))               # eq. (10)
      }
      Sp_w * gam * exp(-gam * w)
    }
    I <- integrate(integrand, 0, Inf, rel.tol = 1e-8)$value
    I - target_cens
  }

  uniroot(objective, c(1e-4, 100), extendInt = "yes", tol = 1e-8)$root
}


# -----------------------------------------------------------------------------
# gen_data: generate one complete dataset of size n.
#
# Steps (for each subject i = 1, ..., n):
#
#   1. Draw the number of latent competing causes M_i:
#        Bernoulli:  M_i ~ Bernoulli(1 - p0)        (0 or 1)
#        Poisson:    M_i ~ Poisson(eta),  eta = -log(p0)
#
#   2. Generate the true event time W_i:
#        If M_i = 0:   W_i = Inf  (cured, event never happens)
#        If M_i >= 1:   draw M_i independent GG lifetimes and take the min.
#                       Bernoulli only ever has M_i = 1 so min is trivial.
#                       Poisson can have M_i > 1 so the min matters.
#
#   3. Draw censoring time C_i ~ Exp(gamma).
#
#   4. Observe:
#        Y_i     = min(W_i, C_i)
#        delta_i = I(W_i <= C_i)   (1 = event, 0 = censored)
#
# Returns a data.frame with columns (y, delta) and saves to data/.
# -----------------------------------------------------------------------------
gen_data <- function(n, p0, q, sigma, lambda, gamma, model = "bernoulli",
                     seed = NULL) {
  if (!is.null(seed)) set.seed(seed)

  if (model == "bernoulli") {
    # M_i in {0, 1}: 1 = susceptible, 0 = cured
    M <- rbinom(n, size = 1, prob = 1 - p0)

    W <- rep(Inf, n)
    n_susc <- sum(M)
    if (n_susc > 0) W[M == 1] <- rgg(n_susc, q, sigma, lambda)

  } else {
    # M_i in {0, 1, 2, ...}: number of competing causes
    eta <- -log(p0)
    M <- rpois(n, lambda = eta)

    # For each subject: if M_i > 0, draw M_i GG lifetimes and take the min
    W <- rep(Inf, n)
    for (i in seq_len(n)) {
      if (M[i] > 0) {
        W[i] <- min(rgg(M[i], q, sigma, lambda))
      }
    }
  }

  # Censoring times C_i ~ Exp(gamma)
  C <- rexp(n, rate = gamma)

  # Observed data
  Y <- pmin(W, C)
  delta <- as.integer(W <= C)

  dat <- data.frame(y = Y, delta = delta)

  # Save to data/ folder
  dir.create("data", showWarnings = FALSE)
  base <- sprintf(
    "data/%s_n%d_p0%.2f_q%.2f_seed%s",
    model, n, p0, q, ifelse(is.null(seed), "none", seed)
  )
  saveRDS(dat, paste0(base, ".rds"))
  write.csv(dat, paste0(base, ".csv"), row.names = FALSE)
  cat("Saved:", paste0(base, ".rds"), "\n")
  cat("Saved:", paste0(base, ".csv"), "\n")

  dat
}


# =============================================================================
# Run: generate datasets from paper §5
# Parameters: n=250, p0=0.30 (cure rate), q=0.50, sigma=1, lambda=1
# Censoring target: 50% overall censoring rate
# Seed: 42 (for reproducibility)
# =============================================================================

# Bernoulli
gamma_hat <- solve_gamma(target_cens = 0.50, p0 = 0.30,
                         q = 0.50, sigma = 1, lambda = 1, model = "bernoulli")
dat_bern <- gen_data(n = 250, p0 = 0.30, q = 0.50, sigma = 1, lambda = 1,
                     gamma = gamma_hat, model = "bernoulli", seed = 42)

# Poisson (same p0 = 0.30, so eta = -log(0.30) ≈ 1.204)
gamma_hat <- solve_gamma(target_cens = 0.50, p0 = 0.30,
                         q = 0.50, sigma = 1, lambda = 1, model = "poisson")
dat_pois <- gen_data(n = 250, p0 = 0.30, q = 0.50, sigma = 1, lambda = 1,
                     gamma = gamma_hat, model = "poisson", seed = 42)
