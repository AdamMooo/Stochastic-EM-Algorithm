# cure_model.R
# ---------------------------------------------------------------------------
# Population survival and likelihood for the COM-Poisson cure rate model with
# generalized gamma lifetimes.
#
# Unified-framework representation (Rodrigues et al. 2009):
#   S_pop(y) = sum_{m=0}^Inf p_m * {S(y)}^m = A_M(S(y))
# where A_M is the probability generating function of the latent competing-
# cause count M. For M ~ COM-Poisson(eta, phi):
#   A_M(s) = Z(eta * s, phi) / Z(eta, phi)
# and the cure fraction is p_0 = 1 / Z(eta, phi).
# ---------------------------------------------------------------------------

source("R/com_poisson.R")
source("R/gen_gamma.R")

#' Cure fraction under COM-Poisson competing-cause count.
#' @param eta linear-predictor-scale parameter (eta = exp(x'beta)).
#' @param phi dispersion parameter.
#' @return scalar in (0, 1).
cure_rate <- function(eta, phi) {
  1 / pcomp_norm_const(eta, phi)
}

#' Population survival function.
#' @param y vector of nonnegative times.
#' @param eta,phi COM-Poisson parameters.
#' @param q,sigma,lambda generalized gamma parameters passed to sgg().
#' @return vector of S_pop(y) values.
s_pop <- function(y, eta, phi, q, sigma, lambda) {
  S0 <- sgg(y, q, sigma, lambda)
  Z_full <- pcomp_norm_const(eta, phi)
  Z_tilt <- vapply(S0, function(s) pcomp_norm_const(eta * s, phi), numeric(1))
  Z_tilt / Z_full
}

#' Population density f_pop(y) = -d/dy S_pop(y).
#' Numerical derivative — replace with closed form once derivation stabilised.
f_pop <- function(y, eta, phi, q, sigma, lambda, h = 1e-5) {
  (s_pop(y - h, eta, phi, q, sigma, lambda) -
     s_pop(y + h, eta, phi, q, sigma, lambda)) / (2 * h)
}

#' Observed-data log-likelihood for right-censored (y, delta) data.
#' @param params named vector: eta, phi, q, sigma, lambda (may include beta later).
#' @param data data.frame with columns y (time) and delta (1 = event, 0 = censored).
#' @return scalar log-likelihood.
loglik_cure <- function(params, data) {
  eta    <- params[["eta"]]
  phi    <- params[["phi"]]
  q      <- params[["q"]]
  sigma  <- params[["sigma"]]
  lambda <- params[["lambda"]]

  S <- s_pop(data$y, eta, phi, q, sigma, lambda)
  f <- f_pop(data$y, eta, phi, q, sigma, lambda)

  d <- data$delta
  ll <- sum(d * log(pmax(f, .Machine$double.eps)) +
            (1 - d) * log(pmax(S, .Machine$double.eps)))
  ll
}
