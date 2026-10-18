# run_simulation.R
# ---------------------------------------------------------------------------
# Simulate a single dataset from the COM-Poisson / GG cure rate model and
# fit both EM and SEM. Entry point for one-off sanity checks.
# ---------------------------------------------------------------------------

source("R/cure_model.R")
source("R/em_algorithm.R")
source("R/sem_algorithm.R")

simulate_cure_data <- function(n, eta, phi, q, sigma, lambda,
                               censor_rate = 0.3, seed = 1) {
  set.seed(seed)
  M <- rcomp(n, eta, phi)
  T_latent <- ifelse(M == 0, Inf, rgg(n, q, sigma, lambda))
  C <- rexp(n, rate = -log(1 - censor_rate))
  y <- pmin(T_latent, C)
  delta <- as.integer(T_latent <= C)
  data.frame(y = y, delta = delta)
}

main <- function() {
  truth <- list(eta = 1.5, phi = 0.8, q = 1.0, sigma = 0.8, lambda = 0.5)
  n_grid <- c(200, 400, 800)

  for (n in n_grid) {
    dat <- simulate_cure_data(n,
                              eta    = truth$eta,
                              phi    = truth$phi,
                              q      = truth$q,
                              sigma  = truth$sigma,
                              lambda = truth$lambda,
                              seed = 1000 + n)

    fit_em  <- em_cure(dat, init = truth)
    fit_sem <- sem_cure(dat, init = truth, n_iter = 2000, burn_in = 500)

    out <- list(n = n, truth = truth, em = fit_em, sem = fit_sem)
    out_path <- sprintf("outputs/sim_single_n%d.rds", n)
    saveRDS(out, out_path)
    message("Wrote ", out_path)
  }
}

if (sys.nframe() == 0L) main()
