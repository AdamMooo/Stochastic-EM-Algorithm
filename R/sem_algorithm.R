# SEM stochastic E-step for the Bernoulli and Poisson cure models.
# The SEM M-step is not implemented yet; use this file to test latent draws.

source("R/cure_model.R")

#' Draw latent cure status or competing-cause counts from their posterior.
#' @param data Data frame with non-negative y and delta (1 = event,
#'   0 = censored).
#' @param params Named parameter list for the selected cure model.
#' @param model Either "bernoulli" or "poisson".
#' @return Bernoulli: logical vector `cured`; Poisson: non-negative cause counts.
sem_s_step <- function(data, params, model = c("bernoulli", "poisson")) {
  model <- match.arg(model)
  if (!is.data.frame(data) || !all(c("y", "delta") %in% names(data)) ||
      nrow(data) == 0L || !is.numeric(data$y) ||
      !is.numeric(data$delta) || anyNA(data$y) ||
      any(!is.finite(data$y)) || any(data$y < 0) || anyNA(data$delta) ||
      any(!data$delta %in% c(0, 1))) {
    stop("data must contain finite non-negative y and binary delta columns.",
         call. = FALSE)
  }

  if (model == "bernoulli") {
    cure_probability <- params$cure_prob
    validate_cure_probability(cure_probability)
    survival <- spop_bern(data$y, cure_probability, params$q,
                          params$sigma, params$lambda)
    if (any(survival[data$delta == 0] == 0)) {
      stop("A censored observation has zero probability under these parameters.",
           call. = FALSE)
    }
    posterior_cure <- cure_probability / survival
    posterior_cure[data$delta == 1] <- 0
    posterior_cure <- pmin(1, pmax(0, posterior_cure))
    return(list(cured = stats::rbinom(
      nrow(data), size = 1, prob = posterior_cure
    ) == 1))
  }

  validate_poisson_rate(params$theta)
  susceptible_survival <- sgg(data$y, params$q, params$sigma, params$lambda)
  causes <- stats::rpois(nrow(data), lambda = params$theta *
                           susceptible_survival)
  causes[data$delta == 1] <- causes[data$delta == 1] + 1L
  list(causes = causes)
}
