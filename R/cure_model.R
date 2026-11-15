# Population survival, density, and observed-data likelihood for Bernoulli and
# Poisson promotion-time cure models with Generalized Gamma lifetimes.

source("R/gen_gamma.R")

validate_cure_probability <- function(cure_prob) {
  if (!is.numeric(cure_prob) || is.complex(cure_prob) ||
      length(cure_prob) != 1L || !is.finite(cure_prob) ||
      cure_prob < 0 || cure_prob > 1) {
    stop("cure_prob must be a number between 0 and 1.", call. = FALSE)
  }
}

validate_poisson_rate <- function(theta) {
  if (!is.numeric(theta) || is.complex(theta) || length(theta) != 1L ||
      !is.finite(theta) || theta <= 0) {
    stop("theta must be a finite positive number.", call. = FALSE)
  }
}

#' Population survival under the Bernoulli mixture cure model.
#' @param y Non-negative follow-up times.
#' @param cure_prob Probability of belonging to the cured group.
#' @inheritParams sgg
#' @return Population survival probabilities.
spop_bern <- function(y, cure_prob, q, sigma, lambda) {
  validate_cure_probability(cure_prob)
  cure_prob + (1 - cure_prob) * sgg(y, q, sigma, lambda)
}

#' Population density under the Bernoulli mixture cure model.
#' @inheritParams spop_bern
#' @return Population density values.
fpop_bern <- function(y, cure_prob, q, sigma, lambda) {
  validate_cure_probability(cure_prob)
  (1 - cure_prob) * dgg(y, q, sigma, lambda)
}

#' Population survival under the Poisson promotion-time cure model.
#' @param y Non-negative follow-up times.
#' @param theta Mean number of competing causes.
#' @inheritParams sgg
#' @return Population survival probabilities.
spop_pois <- function(y, theta, q, sigma, lambda) {
  validate_poisson_rate(theta)
  exp(-theta * (1 - sgg(y, q, sigma, lambda)))
}

#' Population density under the Poisson promotion-time cure model.
#' @inheritParams spop_pois
#' @return Population density values.
fpop_pois <- function(y, theta, q, sigma, lambda) {
  validate_poisson_rate(theta)
  s0 <- sgg(y, q, sigma, lambda)
  theta * dgg(y, q, sigma, lambda) * exp(-theta * (1 - s0))
}

#' Population survival for either supported cure model.
#' @param params Named parameter list; Bernoulli uses cure_prob and Poisson
#'   uses theta. Both require q, sigma, and lambda.
#' @param model Either "bernoulli" or "poisson".
#' @inheritParams sgg
s_pop <- function(y, params, model = c("bernoulli", "poisson")) {
  model <- match.arg(model)
  if (model == "bernoulli") {
    spop_bern(y, params$cure_prob, params$q, params$sigma, params$lambda)
  } else {
    spop_pois(y, params$theta, params$q, params$sigma, params$lambda)
  }
}

#' Population density for either supported cure model.
#' @inheritParams s_pop
f_pop <- function(y, params, model = c("bernoulli", "poisson")) {
  model <- match.arg(model)
  if (model == "bernoulli") {
    fpop_bern(y, params$cure_prob, params$q, params$sigma, params$lambda)
  } else {
    fpop_pois(y, params$theta, params$q, params$sigma, params$lambda)
  }
}

#' Observed-data log-likelihood for right-censored cure-model data.
#' @param params Named list of model parameters.
#' @param data Data frame with non-negative y and delta (1 = event, 0 = censored).
#' @param model Either "bernoulli" or "poisson".
#' @return Log-likelihood.
loglik_cure <- function(params, data, model = c("bernoulli", "poisson")) {
  model <- match.arg(model)
  if (!is.data.frame(data) || !all(c("y", "delta") %in% names(data)) ||
      nrow(data) == 0L || !is.numeric(data$y) ||
      !is.numeric(data$delta) || anyNA(data$y) ||
      any(!is.finite(data$y)) || any(data$y < 0) || anyNA(data$delta) ||
      any(!data$delta %in% c(0, 1))) {
    stop("data must contain finite non-negative y and binary delta columns.",
         call. = FALSE)
  }

  survival <- s_pop(data$y, params, model)
  density <- f_pop(data$y, params, model)
  if (anyNA(survival) || anyNA(density) ||
      any(survival < 0 | survival > 1) || any(density < 0)) {
    return(-Inf)
  }

  events <- data$delta == 1
  if (any(density[events] == 0) || any(survival[!events] == 0)) {
    return(-Inf)
  }
  sum(log(density[events])) + sum(log(survival[!events]))
}
