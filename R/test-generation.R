# Test: check that gen_data produces sensible data.
#
# Approach: generate a large sample (n = 50,000) with NO censoring so we
# can see the raw event times. Then check three things:
#   1. Cure fraction is close to p0 = 0.30
#   2. Poisson mean event time < Bernoulli mean event time
#      (taking the min of multiple lifetimes makes events happen sooner)
#   3. Both means and variances are in a reasonable range
source("R/dataset-generation.R")

# Same parameters as the paper §5 datasets
p0 <- 0.30
q <- 0.50
sigma <- 1
lambda <- 1
n <- 50000
gamma_tiny <- 1e-8 # essentially no censoring

# Generate large samples
dat_bern <- gen_data(n, p0, q, sigma, lambda, gamma_tiny,
                     model = "bernoulli", seed = 123)
dat_pois <- gen_data(n, p0, q, sigma, lambda, gamma_tiny,
                     model = "poisson", seed = 456)

# Event times only (delta = 1, i.e. susceptible subjects)
W_bern <- dat_bern$y[dat_bern$delta == 1]
W_pois <- dat_pois$y[dat_pois$delta == 1]

# --- Check 1: cure fraction ---
cure_bern <- mean(dat_bern$delta == 0)
cure_pois <- mean(dat_pois$delta == 0)
cat("=== Cure fraction (should be ~0.30) ===\n")
cat("Bernoulli:", round(cure_bern, 3), "\n")
cat("Poisson:  ", round(cure_pois, 3), "\n\n")

# --- Check 2: mean and variance ---
cat("=== Event times (susceptible subjects only) ===\n")
cat("Bernoulli  mean:", round(mean(W_bern), 4),
    "  var:", round(var(W_bern), 4), "\n")
cat("Poisson    mean:", round(mean(W_pois), 4),
    "  var:", round(var(W_pois), 4), "\n\n")

# --- Check 3: Poisson mean < Bernoulli mean ---
cat("=== Key check ===\n")
if (mean(W_pois) < mean(W_bern)) {
  cat("PASS: Poisson mean < Bernoulli mean (min of multiple lifetimes)\n")
} else {
  cat("FAIL: Poisson mean should be smaller than Bernoulli mean\n")
}
