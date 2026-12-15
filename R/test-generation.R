# Quick checks on the generated datasets.
source("R/dataset-generation.R")

# --- Part A: the paper datasets (n=250, 50% target censoring) ---

dat_bern_250 <- readRDS("data/bernoulli_n250_p00.30_q0.50_seed42.rds")
dat_pois_250 <- readRDS("data/poisson_n250_p00.30_q0.50_seed42.rds")

cat("Part A: paper datasets (n=250)\n")
cat("  Bernoulli proportion censored:", mean(dat_bern_250$delta == 0), "\n")
cat("  Poisson   proportion censored:", mean(dat_pois_250$delta == 0), "\n")

stopifnot(all(dat_bern_250$y > 0))
stopifnot(all(dat_pois_250$y > 0))


# --- Part B: large sample to verify solve_gamma + gen_data ---

p0 <- 0.30; q <- 0.50; sigma <- 1; lambda <- 1; n <- 50000

gamma_hat_bern <- solve_gamma(0.50, p0, q, sigma, lambda, model = "bernoulli")
gamma_hat_pois <- solve_gamma(0.50, p0, q, sigma, lambda, model = "poisson")

dat_bern <- gen_data(n, p0, q, sigma, lambda, gamma_hat_bern,
                     model = "bernoulli", seed = 123)
dat_pois <- gen_data(n, p0, q, sigma, lambda, gamma_hat_pois,
                     model = "poisson", seed = 456)

cat("\nPart B: large sample (n=50,000, 50% target)\n")
cat("  gamma_hat  Bernoulli:", round(gamma_hat_bern, 4), "\n")
cat("  gamma_hat  Poisson:  ", round(gamma_hat_pois, 4), "\n")
cat("  Prop. censored Bern: ", round(mean(dat_bern$delta == 0), 3), "\n")
cat("  Prop. censored Pois: ", round(mean(dat_pois$delta == 0), 3), "\n")

# Proportion censored should be close to the 50% target
stopifnot(abs(mean(dat_bern$delta == 0) - 0.50) < 0.02)
stopifnot(abs(mean(dat_pois$delta == 0) - 0.50) < 0.02)

# Poisson mean event time should be shorter (min of multiple lifetimes)
W_bern <- dat_bern$y[dat_bern$delta == 1]
W_pois <- dat_pois$y[dat_pois$delta == 1]
cat("  Mean event time Bern:", round(mean(W_bern), 4), "\n")
cat("  Mean event time Pois:", round(mean(W_pois), 4), "\n")
stopifnot(mean(W_pois) < mean(W_bern))
