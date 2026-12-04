# Bernoulli cure rate model — simple dataset generation (paper §5, step 1).
# One group, no covariates. Generates Y_i and delta_i.
source("R/models.R")

# --- Direct GG random sampling via gamma-transform ---
rgg <- function(n, q, sigma, lambda) {
  if (q == 0) {
    exp(sigma * rnorm(n)) / lambda # lognormal limit
  } else {
    z <- rgamma(n, shape = 1 / q^2, rate = 1)
    (z * q^2)^(sigma / q) / lambda # gamma transform
  }
}

# --- Eq. (36), single group: solve for censoring rate gamma ---
# P(censored) = p0 + (1-p0) * integral S_GG(w) * gamma * exp(-gamma*w) dw
solve_gamma <- function(target_cens, p0, q, sigma, lambda) {
  if (target_cens <= p0) stop("target censoring must exceed cure rate p0")

  objective <- function(gam) {
    integrand <- function(w) gg_surv(w, q, sigma, lambda) * gam * exp(-gam * w)
    I <- integrate(integrand, 0, Inf, rel.tol = 1e-8)$value
    p0 + (1 - p0) * I - target_cens
  }

  uniroot(objective, c(1e-4, 100), extendInt = "yes", tol = 1e-8)$root
}

# --- Generate one Bernoulli dataset ---
gen_data <- function(n, p0, q, sigma, lambda, gamma, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)

  # 1. Cured or susceptible?
  M <- rbinom(n, size = 1, prob = 1 - p0) # M=1 susceptible, M=0 cured

  # 2. Lifetimes
  W <- rep(Inf, n)
  n_susc <- sum(M)
  if (n_susc > 0) W[M == 1] <- rgg(n_susc, q, sigma, lambda)

  # 3. Censoring times
  C <- rexp(n, rate = gamma)

  # 4. Observed
  Y <- pmin(W, C)
  delta <- as.integer(W <= C)

  dat <- data.frame(y = Y, delta = delta)

  # Save to data/ folder
  dir.create("data", showWarnings = FALSE)
  base <- sprintf(
    "data/bernoulli_n%d_p0%.2f_q%.2f_seed%s",
    n, p0, q, ifelse(is.null(seed), "none", seed)
  )
  saveRDS(dat, paste0(base, ".rds"))
  write.csv(dat, paste0(base, ".csv"), row.names = FALSE)
  cat("Saved:", paste0(base, ".rds"), "\n")
  cat("Saved:", paste0(base, ".csv"), "\n")

  dat
}

# --- Run: generate the Bernoulli dataset from paper §5 ---
# Parameters: n=250, p0=0.30 (cure rate), q=0.50, sigma=1, lambda=1
# Censoring target: 50% overall censoring rate
# Seed: 42 (for reproducibility)
gamma_hat <- solve_gamma(target_cens = 0.50, p0 = 0.30,
                         q = 0.50, sigma = 1, lambda = 1)
dat <- gen_data(n = 250, p0 = 0.30, q = 0.50, sigma = 1, lambda = 1,
                gamma = gamma_hat, seed = 42)
