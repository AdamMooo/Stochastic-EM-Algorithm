# Generate observed right-censored data for the Bernoulli and Poisson cure
# models with Generalized Gamma event times. No model-fitting algorithm is run.

source("R/cure_model.R")

#' Simulate right-censored cure-model data.
#' @param n Number of subjects.
#' @param model Either "bernoulli" or "poisson".
#' @param q,sigma,lambda Generalized Gamma lifetime parameters.
#' @param cure_prob Bernoulli-model cure probability.
#' @param theta Poisson-model mean number of causes.
#' @param censoring_rate Positive rate of independent exponential censoring.
#' @param seed Optional random seed.
#' @param keep_latent Include latent cure, cause-count, and time columns.
#' @return Data frame with y and delta, and optionally latent variables.
simulate_cure_data <- function(n, model = c("bernoulli", "poisson"),
                               q = 1, sigma = 0.8, lambda = 0.5,
                               cure_prob = NULL, theta = NULL,
                               censoring_rate = 0.3, seed = NULL,
                               keep_latent = FALSE) {
  model <- match.arg(model)
  if (!is.numeric(n) || is.complex(n) || length(n) != 1L ||
      !is.finite(n) || n < 1 || n > .Machine$integer.max ||
      n != as.integer(n)) {
    stop("n must be a positive integer.", call. = FALSE)
  }
  validate_gg_parameters(q, sigma, lambda)
  if (!is.numeric(censoring_rate) || is.complex(censoring_rate) ||
      length(censoring_rate) != 1L || !is.finite(censoring_rate) ||
      censoring_rate <= 0) {
    stop("censoring_rate must be finite and positive.", call. = FALSE)
  }
  if (!is.logical(keep_latent) || length(keep_latent) != 1L ||
      is.na(keep_latent)) {
    stop("keep_latent must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.null(seed)) {
    if (!is.numeric(seed) || is.complex(seed) || length(seed) != 1L ||
        !is.finite(seed) || seed < 0 ||
        seed > .Machine$integer.max || seed != as.integer(seed)) {
      stop("seed must be a single finite integer or NULL.", call. = FALSE)
    }
    set.seed(seed)
  }

  if (model == "bernoulli") {
    if (is.null(cure_prob)) {
      stop("For the Bernoulli model, supply cure_prob between 0 and 1.",
           call. = FALSE)
    }
    validate_cure_probability(cure_prob)
    if (!is.null(theta)) {
      stop("theta is only used by the Poisson model.", call. = FALSE)
    }
    causes <- stats::rbinom(n, size = 1, prob = 1 - cure_prob)
  } else {
    if (is.null(theta)) {
      stop("For the Poisson model, supply a positive theta.", call. = FALSE)
    }
    validate_poisson_rate(theta)
    if (!is.null(cure_prob)) {
      stop("cure_prob is only used by the Bernoulli model.", call. = FALSE)
    }
    causes <- stats::rpois(n, lambda = theta)
  }

  event_time <- rep(Inf, n)
  subject <- rep(seq_len(n), times = causes)
  if (length(subject) > 0L) {
    cause_times <- rgg(length(subject), q, sigma, lambda)
    minimum_times <- tapply(cause_times, subject, min)
    event_time[as.integer(names(minimum_times))] <- as.numeric(minimum_times)
  }

  censor_time <- stats::rexp(n, rate = censoring_rate)
  y <- pmin(event_time, censor_time)
  delta <- as.integer(event_time <= censor_time)
  result <- data.frame(y = y, delta = delta)

  if (keep_latent) {
    result$cured <- causes == 0
    result$causes <- as.integer(causes)
    result$event_time <- event_time
    result$censor_time <- censor_time
  }
  result
}

#' Generate and optionally save one simulated dataset.
#' @param model Either "bernoulli" or "poisson".
#' @param n Number of subjects.
#' @param params Named list of model and lifetime parameters.
#' @param seed Optional random seed.
#' @param save_to Optional RDS output path.
#' @return List containing the observed data, model name, and generating values.
run_simulation <- function(model = c("bernoulli", "poisson"), n = 200,
                           params, seed = 20261114, save_to = NULL) {
  model <- match.arg(model)
  dat <- do.call(
    simulate_cure_data,
    c(list(n = n, model = model, seed = seed), params)
  )
  result <- list(model = model, n = n, params = params, seed = seed,
                 data = dat)

  if (!is.null(save_to)) {
    output_dir <- dirname(save_to)
    if (!dir.exists(output_dir)) {
      dir.create(output_dir, recursive = TRUE)
    }
    saveRDS(result, save_to)
    message("Saved ", save_to)
  }
  result
}

main <- function() {
  lifetime <- list(q = 1, sigma = 0.8, lambda = 0.5,
                   censoring_rate = 0.3)
  bernoulli <- run_simulation(
    model = "bernoulli", n = 200,
    params = c(lifetime, list(cure_prob = 0.3)),
    seed = 20261114, save_to = "outputs/example_bernoulli.rds"
  )
  poisson <- run_simulation(
    model = "poisson", n = 200,
    params = c(lifetime, list(theta = 1)),
    seed = 20261115, save_to = "outputs/example_poisson.rds"
  )

  for (sim in list(bernoulli, poisson)) {
    message(sprintf(
      "%s: n=%d, observed event fraction=%.3f, cure fraction=%.3f",
      sim$model, sim$n, mean(sim$data$delta),
      if (sim$model == "bernoulli") sim$params$cure_prob else
        exp(-sim$params$theta)
    ))
  }
}

if (sys.nframe() == 0L) main()
