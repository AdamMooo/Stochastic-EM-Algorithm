# Test: validate the datasets produced by dataset-generation.R.
#
# We check two things:
#
# Part A — the real paper datasets (n=250, 50% target censoring).
#   1. Overall proportion censored is near 50% (what solve_gamma targets).
#   2. All observed times are positive.
#
# Part B — a large sample (n=50,000) with gamma_hat from solve_gamma.
#   3. Proportion censored ≈ 50% (the target censoring level).
#   4. Poisson mean event time < Bernoulli mean event time
#      (taking the min of multiple lifetimes makes events happen sooner).
source("R/dataset-generation.R")

# =========================================================================
# Part A: validate the actual paper datasets (n = 250, 50% censoring)
# =========================================================================
dat_bern_250 <- readRDS("data/bernoulli_n250_p00.30_q0.50_seed42.rds")
dat_pois_250 <- readRDS("data/poisson_n250_p00.30_q0.50_seed42.rds")

cat("=== Part A: paper datasets (n=250, target 50% censoring) ===\n\n")

prop_cens_bern <- mean(dat_bern_250$delta == 0)
prop_cens_pois <- mean(dat_pois_250$delta == 0)
cat("Bernoulli proportion censored:", round(prop_cens_bern, 3), "\n")
cat("Poisson   proportion censored:", round(prop_cens_pois, 3), "\n")

# With n=250 there is sampling noise, but it should be in a reasonable range
stopifnot(prop_cens_bern > 0.30 & prop_cens_bern < 0.70)
stopifnot(prop_cens_pois > 0.30 & prop_cens_pois < 0.70)
cat("PASS: proportion censored in plausible range around 50%\n\n")

# All observed times should be positive
stopifnot(all(dat_bern_250$y > 0))
stopifnot(all(dat_pois_250$y > 0))
cat("PASS: all observed times are positive\n\n")

# =========================================================================
# Part B: large sample with gamma_hat (verify gen_data + solve_gamma)
# =========================================================================
cat("=== Part B: large sample with gamma_hat (n=50,000, 50% censoring) ===\n\n")

p0 <- 0.30; q <- 0.50; sigma <- 1; lambda <- 1; n <- 50000
target_cens <- 0.50

gamma_hat_bern <- solve_gamma(target_cens, p0, q, sigma, lambda, model = "bernoulli")
gamma_hat_pois <- solve_gamma(target_cens, p0, q, sigma, lambda, model = "poisson")
cat("gamma_hat (Bernoulli):", round(gamma_hat_bern, 4), "\n")
cat("gamma_hat (Poisson):  ", round(gamma_hat_pois, 4), "\n\n")

dat_bern <- gen_data(n, p0, q, sigma, lambda, gamma_hat_bern,
                     model = "bernoulli", seed = 123)
dat_pois <- gen_data(n, p0, q, sigma, lambda, gamma_hat_pois,
                     model = "poisson", seed = 456)

# --- Check 1: proportion censored ≈ target 50% ---
prop_cens_bern <- mean(dat_bern$delta == 0)
prop_cens_pois <- mean(dat_pois$delta == 0)
cat("Proportion censored (should be ~0.50):\n")
cat("  Bernoulli:", round(prop_cens_bern, 3), "\n")
cat("  Poisson:  ", round(prop_cens_pois, 3), "\n")
stopifnot(abs(prop_cens_bern - target_cens) < 0.02)
stopifnot(abs(prop_cens_pois - target_cens) < 0.02)
cat("PASS: proportion censored matches target\n\n")

# --- Check 2: Poisson mean < Bernoulli mean ---
W_bern <- dat_bern$y[dat_bern$delta == 1]
W_pois <- dat_pois$y[dat_pois$delta == 1]

cat("Event times (susceptible subjects only):\n")
cat("  Bernoulli  mean:", round(mean(W_bern), 4),
    "  var:", round(var(W_bern), 4), "\n")
cat("  Poisson    mean:", round(mean(W_pois), 4),
    "  var:", round(var(W_pois), 4), "\n")

if (mean(W_pois) < mean(W_bern)) {
  cat("PASS: Poisson mean < Bernoulli mean (min of multiple lifetimes)\n")
} else {
  stop("FAIL: Poisson mean should be smaller than Bernoulli mean")
}
