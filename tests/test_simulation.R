source("simulations/run_simulation.R")
source("R/sem_algorithm.R")

bernoulli_params <- list(cure_prob = 0.3, q = 1, sigma = 0.8, lambda = 0.5)
poisson_params <- list(theta = 1, q = 1, sigma = 0.8, lambda = 0.5)

bern <- do.call(
  simulate_cure_data,
  c(list(n = 5000, model = "bernoulli", seed = 1201,
         censoring_rate = 0.3, keep_latent = TRUE), bernoulli_params)
)
pois <- do.call(
  simulate_cure_data,
  c(list(n = 5000, model = "poisson", seed = 1202,
         censoring_rate = 0.3, keep_latent = TRUE), poisson_params)
)

stopifnot(
  nrow(bern) == 5000L,
  nrow(pois) == 5000L,
  all(is.finite(bern$y)),
  all(is.finite(pois$y)),
  all(bern$delta %in% c(0L, 1L)),
  all(pois$delta %in% c(0L, 1L)),
  all(bern$causes %in% c(0L, 1L)),
  all(pois$causes >= 0L),
  all(is.infinite(bern$event_time[bern$cured])),
  all(is.finite(bern$event_time[!bern$cured])),
  all(is.infinite(pois$event_time[pois$cured])),
  all(is.finite(pois$event_time[!pois$cured])),
  abs(mean(bern$cured) - bernoulli_params$cure_prob) < 0.03,
  abs(mean(pois$cured) - exp(-poisson_params$theta)) < 0.03,
  identical(
    simulate_cure_data(n = 20, model = "bernoulli", cure_prob = 0.3,
                       seed = 42),
    simulate_cure_data(n = 20, model = "bernoulli", cure_prob = 0.3,
                       seed = 42)
  ) == TRUE,
  sgg(0, q = 1, sigma = 0.8, lambda = 0.5) == 1,
  dgg(1, q = 1, sigma = 0.8, lambda = 0.5) > 0,
  all(is.finite(rgg(100, q = 0, sigma = 0.8, lambda = 0.5)))
)

stopifnot(
  is.finite(loglik_cure(bernoulli_params, bern, "bernoulli")),
  is.finite(loglik_cure(poisson_params, pois, "poisson"))
)

bern_draw <- sem_s_step(bern, bernoulli_params, "bernoulli")$cured
pois_draw <- sem_s_step(pois, poisson_params, "poisson")$causes
stopifnot(
  !any(bern_draw[bern$delta == 1]),
  all(pois_draw[pois$delta == 1] >= 1L),
  all(pois_draw[pois$delta == 0] >= 0L)
)

message("Simulation, likelihood, and SEM S-step checks passed.")
