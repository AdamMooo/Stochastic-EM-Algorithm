# com_poisson.R
# ---------------------------------------------------------------------------
# COM-Poisson distribution utilities.
#
# The Conway-Maxwell-Poisson (COM-Poisson) distribution has pmf
#
#     P(M = m) = eta^m / ((m!)^phi * Z(eta, phi)),   m = 0, 1, 2, ...
#
# where Z(eta, phi) = sum_{j=0}^Inf eta^j / (j!)^phi is the normalizing
# constant. Reduces to Poisson (phi = 1), geometric (phi = 0, eta < 1),
# and Bernoulli (phi -> Inf). phi > 1 is under-dispersed, phi < 1 is
# over-dispersed.
# ---------------------------------------------------------------------------

#' COM-Poisson normalizing constant Z(eta, phi).
#'
#' @param eta Positive rate-like parameter.
#' @param phi Non-negative dispersion parameter.
#' @param tol Truncation tolerance on terms (default 1e-10).
#' @param max_terms Hard cap on series length (default 1e5).
#' @return Scalar numeric Z.
pcomp_norm_const <- function(eta, phi, tol = 1e-10, max_terms = 1e5) {
  stopifnot(eta > 0, phi >= 0)
  # TODO: implement truncation loop; use log-space accumulation for stability.
  stop("pcomp_norm_const() not yet implemented.")
}

#' COM-Poisson pmf.
#'
#' @param m Non-negative integer vector.
#' @param eta Rate parameter.
#' @param phi Dispersion parameter.
#' @return Vector of probabilities P(M = m).
dcomp <- function(m, eta, phi) {
  stopifnot(all(m >= 0), eta > 0, phi >= 0)
  # TODO: implement via log pmf and exp.
  stop("dcomp() not yet implemented.")
}

#' Draw from the COM-Poisson distribution.
#'
#' @param n Number of draws.
#' @param eta Rate parameter.
#' @param phi Dispersion parameter.
#' @return Integer vector of length n.
rcomp <- function(n, eta, phi) {
  stopifnot(n >= 0, eta > 0, phi >= 0)
  # TODO: implement via inverse-CDF sampling against truncated pmf.
  stop("rcomp() not yet implemented.")
}
