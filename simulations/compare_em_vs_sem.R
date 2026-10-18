# compare_em_vs_sem.R
# ---------------------------------------------------------------------------
# Core thesis experiment: compare EM vs SEM across a grid of (n, phi, q) with
# B replications. Record bias, MSE, and empirical coverage of 95% intervals.
# Saves results to outputs/sim_results.rds.
# ---------------------------------------------------------------------------

source("R/cure_model.R")
source("R/em_algorithm.R")
source("R/sem_algorithm.R")
source("simulations/run_simulation.R")

run_one <- function(n, phi, q, B = 500, truth_base, seed_base = 20260101) {
  truth <- truth_base
  truth$phi <- phi
  truth$q   <- q

  res <- vector("list", B)
  for (b in seq_len(B)) {
    seed_b <- seed_base + 1000 * b + 7 * n + round(100 * phi) + round(10 * q)
    dat <- simulate_cure_data(n,
                              eta    = truth$eta,
                              phi    = truth$phi,
                              q      = truth$q,
                              sigma  = truth$sigma,
                              lambda = truth$lambda,
                              seed = seed_b)

    em  <- em_cure(dat, init = truth, max_iter = 500)
    sem <- sem_cure(dat, init = truth, n_iter = 2000, burn_in = 500,
                    seed = seed_b + 1)

    res[[b]] <- list(
      n = n, phi = phi, q = q, rep = b,
      em_params  = em$params,
      sem_params = sem$params,
      sem_sd     = sem$sd
    )
  }
  res
}

main <- function() {
  truth_base <- list(eta = 1.5, phi = 0.8, q = 1.0, sigma = 0.8, lambda = 0.5)
  grid <- expand.grid(n   = c(200, 400, 800),
                      phi = c(0.5, 1.0, 1.5),
                      q   = c(0.5, 1.0, 1.5))

  all_res <- vector("list", nrow(grid))
  for (i in seq_len(nrow(grid))) {
    g <- grid[i, ]
    message(sprintf("Cell %d/%d: n=%d phi=%.2f q=%.2f",
                    i, nrow(grid), g$n, g$phi, g$q))
    all_res[[i]] <- run_one(g$n, g$phi, g$q, B = 500,
                            truth_base = truth_base)
  }

  saveRDS(all_res, "outputs/sim_results.rds")
  message("Saved outputs/sim_results.rds")
}

if (sys.nframe() == 0L) main()
