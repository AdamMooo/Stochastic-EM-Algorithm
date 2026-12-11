# Test: validate the datasets produced by dataset-generation.R.
#
# We check two things:
#
# Part A — the real paper datasets (n=250, 50% target censoring).
#   1. Overall censoring rate is near 50% (what solve_gamma targets).
#   2. All observed times are positive.
#
# Part B — a large no-censoring sample (n=50,000) to verify gen_data logic.
#   3. Censoring fraction ≈ cure rate p0=0.30 (with no censoring, only
#      cured subjects have delta=0, so these should coincide).
#   4. Poisson mean event time < Bernoulli mean event time
#      (taking the min of multiple lifetimes makes events happen sooner).
source("R/dataset-generation.R")

# =========================================================================
# Part A: validate the actual paper datasets (n = 250, 50% censoring)
# =========================================================================
dat_bern_250 <- readRDS("data/bernoulli_n250_p00.30_q0.50_seed42.rds")
dat_pois_250 <- readRDS("data/poisson_n250_p00.30_q0.50_seed42.rds")

cat("=== Part A: paper datasets (n=250, target 50% censoring) ===\n\n")

cens_bern <- mean(dat_bern_250$delta == 0)
cens_pois <- mean(dat_pois_250$delta == 0)
cat("Bernoulli censoring rate:", round(cens_bern, 3), "\n")
cat("Poisson   censoring rate:", round(cens_pois, 3), "\n")

# With n=250 there is sampling noise, but it should be in a reasonable range
stopifnot(cens_bern > 0.30 & cens_bern < 0.70)
stopifnot(cens_pois > 0.30 & cens_pois < 0.70)
cat("PASS: censoring rates in plausible range around 50%\n\n")

# All observed times should be positive
stopifnot(all(dat_bern_250$y > 0))
stopifnot(all(dat_pois_250$y > 0))
cat("PASS: all observed times are positive\n\n")

# =========================================================================
# Part B: large sample with no censoring (verify gen_data logic)
# =========================================================================
cat("=== Part B: large sample, no censoring (n=50,000) ===\n\n")

p0 <- 0.30; q <- 0.50; sigma <- 1; lambda <- 1; n <- 50000
gamma_tiny <- 1e-8  # essentially no censoring

dat_bern <- gen_data(n, p0, q, sigma, lambda, gamma_tiny,
                     model = "bernoulli", seed = 123)
dat_pois <- gen_data(n, p0, q, sigma, lambda, gamma_tiny,
                     model = "poisson", seed = 456)

# --- Check 1: censoring fraction ≈ cure rate (no censoring → only cured are censored) ---
cure_bern <- mean(dat_bern$delta == 0)
cure_pois <- mean(dat_pois$delta == 0)
cat("Censoring fraction (should be ~0.30, the cure rate):\n")
cat("  Bernoulli:", round(cure_bern, 3), "\n")
cat("  Poisson:  ", round(cure_pois, 3), "\n")
stopifnot(abs(cure_bern - p0) < 0.02)
stopifnot(abs(cure_pois - p0) < 0.02)
cat("PASS: censoring fractions match cure rate\n\n")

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
