# Dataset generation for cure rate models (paper Section 5).
# Single group, no covariates. Generates observed times Y_i and
# event indicators delta_i for the Bernoulli and Poisson models.
source("R/models.R")


# Draw n samples from a Generalized Gamma using the gamma-transform
# method from Balakrishnan & Pal (2015). When q = 0 this reduces
# to the lognormal.
rgg <- function(n, q, sigma, lambda) {
  if (q == 0) {
    exp(sigma * rnorm(n)) / lambda
  } else {
    z <- rgamma(n, shape = 1 / q^2, rate = 1)
    (z * q^2)^(sigma / q) / lambda
  }
}


# Find the exponential censoring rate gamma that gives a desired
# overall proportion censored. We integrate the population survival
# Sp(w) against the exponential censoring density and solve with
# uniroot.
solve_gamma <- function(target_cens, p0, q, sigma, lambda, model = "bernoulli") {
  eta <- if (model == "bernoulli") 1 - p0 else -log(p0)

  objective <- function(gam) {
    integrand <- function(w) {
      S_gg <- gg_surv(w, q, sigma, lambda)
      Sp_w <- if (model == "bernoulli") {
        p0 + (1 - p0) * S_gg
      } else {
        exp(-eta * (1 - S_gg))
      }
      Sp_w * gam * exp(-gam * w)
    }
    integrate(integrand, 0, Inf, rel.tol = 1e-8)$value - target_cens
  }

  uniroot(objective, c(1e-4, 100), extendInt = "yes", tol = 1e-8)$root
}


# Generate a dataset of size n. For each subject we draw the number
# of latent causes M_i, then GG lifetimes if M_i > 0 (cured subjects
# get W_i = Inf). Censoring times are Exp(gamma). Returns a
# data.frame(y, delta) and saves .rds and .csv to data/.
gen_data <- function(n, p0, q, sigma, lambda, gamma, model = "bernoulli",
                     seed = NULL) {
  if (!is.null(seed)) set.seed(seed)

  if (model == "bernoulli") {
    M <- rbinom(n, size = 1, prob = 1 - p0)
    W <- rep(Inf, n)
    n_susc <- sum(M)
    if (n_susc > 0) W[M == 1] <- rgg(n_susc, q, sigma, lambda)

  } else {
    eta <- -log(p0)
    M <- rpois(n, lambda = eta)
    W <- rep(Inf, n)
    for (i in seq_len(n)) {
      if (M[i] > 0) W[i] <- min(rgg(M[i], q, sigma, lambda))
    }
  }

  C <- rexp(n, rate = gamma)
  Y <- pmin(W, C)
  delta <- as.integer(W <= C)
  dat <- data.frame(y = Y, delta = delta)

  dir.create("data", showWarnings = FALSE)
  base <- sprintf("data/%s_n%d_p0%.2f_q%.2f_seed%s",
                  model, n, p0, q, ifelse(is.null(seed), "none", seed))
  saveRDS(dat, paste0(base, ".rds"))
  write.csv(dat, paste0(base, ".csv"), row.names = FALSE)

  dat
}


# --- Generate the paper datasets (Section 5) ---
# n=250, p0=0.30, q=0.50, sigma=1, lambda=1, 50% censoring target

gamma_hat <- solve_gamma(target_cens = 0.50, p0 = 0.30,
                         q = 0.50, sigma = 1, lambda = 1, model = "bernoulli")
dat_bern <- gen_data(n = 250, p0 = 0.30, q = 0.50, sigma = 1, lambda = 1,
                     gamma = gamma_hat, model = "bernoulli", seed = 42)

gamma_hat <- solve_gamma(target_cens = 0.50, p0 = 0.30,
                         q = 0.50, sigma = 1, lambda = 1, model = "poisson")
dat_pois <- gen_data(n = 250, p0 = 0.30, q = 0.50, sigma = 1, lambda = 1,
                     gamma = gamma_hat, model = "poisson", seed = 42)
