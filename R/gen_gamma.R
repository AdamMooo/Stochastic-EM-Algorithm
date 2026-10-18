# gen_gamma.R
# ---------------------------------------------------------------------------
# Generalized Gamma distribution utilities (Stacy / Prentice parameterization).
#
# Parameters: scale lambda > 0, shape sigma > 0, shape q in R.
# Special cases:
#   q = 1          -> Weibull
#   q = sigma      -> Gamma
#   q = sigma = 1  -> Exponential
#   q -> 0         -> Lognormal
# ---------------------------------------------------------------------------

#' Generalized Gamma survival function.
#'
#' S(t) = Gamma(q^-2, q^-2 (lambda t)^(q/sigma)) / Gamma(q^-2),
#' where Gamma(a, x) is the upper incomplete gamma.
#'
#' @param t Non-negative numeric vector of times.
#' @param q,sigma,lambda Parameters.
#' @return Vector of survival values.
sgg <- function(t, q, sigma, lambda) {
  stopifnot(all(t >= 0), sigma > 0, lambda > 0)
  # TODO: implement; handle q -> 0 (lognormal limit) separately.
  stop("sgg() not yet implemented.")
}

#' Generalized Gamma density.
#'
#' @inheritParams sgg
dgg <- function(t, q, sigma, lambda) {
  stopifnot(all(t >= 0), sigma > 0, lambda > 0)
  stop("dgg() not yet implemented.")
}

#' Draw from the Generalized Gamma.
#'
#' @param n Number of draws.
#' @inheritParams sgg
rgg <- function(n, q, sigma, lambda) {
  stopifnot(n >= 0, sigma > 0, lambda > 0)
  # Hint: generate W ~ Gamma(shape = q^-2, rate = 1), then
  # T = (q^2 W)^(sigma / q) / lambda.
  stop("rgg() not yet implemented.")
}
