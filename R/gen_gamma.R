# Generalized Gamma distribution utilities in the Stacy parameterisation.
#
# Parameters: q in R, sigma > 0, and rate lambda > 0. For q != 0,
# U = (lambda * T)^(q / sigma) / q^2 follows Gamma(1 / q^2, rate = 1).
# At q = 0, log(T) is Normal(-log(lambda), sigma^2).

validate_gg_parameters <- function(q, sigma, lambda) {
  if (!is.numeric(q) || is.complex(q) || length(q) != 1L ||
      !is.finite(q) || !is.numeric(sigma) || is.complex(sigma) ||
      length(sigma) != 1L || !is.finite(sigma) || sigma <= 0 ||
      !is.numeric(lambda) || is.complex(lambda) || length(lambda) != 1L ||
      !is.finite(lambda) || lambda <= 0) {
    stop("Require finite q, sigma > 0, and lambda > 0.", call. = FALSE)
  }
}

validate_gg_times <- function(t) {
  if (!is.numeric(t) || is.complex(t) || anyNA(t) || any(t < 0)) {
    stop("Times must be non-negative numeric values.", call. = FALSE)
  }
}

#' Generalized Gamma survival function.
#' @param t Non-negative numeric vector of times.
#' @param q,sigma,lambda Generalized Gamma parameters.
#' @return Survival probabilities.
sgg <- function(t, q, sigma, lambda) {
  validate_gg_parameters(q, sigma, lambda)
  validate_gg_times(t)

  if (abs(q) < 1e-8) {
    return(stats::plnorm(t, meanlog = -log(lambda), sdlog = sigma,
                         lower.tail = FALSE))
  }
  if (any(t == 0)) {
    result <- numeric(length(t))
    positive <- t > 0
    result[!positive] <- 1
    if (!any(positive)) return(result)
    log_u <- (q / sigma) * (log(lambda) + log(t[positive])) -
      2 * log(abs(q))
    u <- exp(log_u)
  } else {
    result <- numeric(length(t))
    log_u <- (q / sigma) * (log(lambda) + log(t)) - 2 * log(abs(q))
    u <- exp(log_u)
  }

  tail <- if (q > 0) {
    stats::pgamma(u, shape = 1 / q^2, lower.tail = FALSE)
  } else {
    stats::pgamma(u, shape = 1 / q^2, lower.tail = TRUE)
  }
  if (any(t == 0)) {
    result[t > 0] <- tail
    return(result)
  }
  tail
}

#' Generalized Gamma density.
#' @inheritParams sgg
#' @return Density values.
dgg <- function(t, q, sigma, lambda) {
  validate_gg_parameters(q, sigma, lambda)
  validate_gg_times(t)

  if (abs(q) < 1e-8) {
    return(stats::dlnorm(t, meanlog = -log(lambda), sdlog = sigma))
  }

  result <- numeric(length(t))
  positive <- t > 0 & is.finite(t)
  if (any(positive)) {
    log_t <- log(t[positive])
    log_u <- (q / sigma) * (log(lambda) + log_t) - 2 * log(abs(q))
    u <- exp(log_u)
    log_density <- log(abs(q)) - log(sigma) - log_t -
      lgamma(1 / q^2) + (1 / q^2) * log_u - u
    result[positive] <- exp(log_density)
    result[positive & !is.finite(result)] <- 0
  }

  zero <- t == 0
  if (any(zero) && q > 0) {
    power <- 1 / (sigma * q) - 1
    log_constant <- log(q) - log(sigma) - lgamma(1 / q^2) -
      2 * log(q) / q^2 + log(lambda) / (sigma * q)
    result[zero] <- if (power > 0) 0 else if (power < 0) Inf else exp(log_constant)
  }
  result
}

#' Draw from the Generalized Gamma distribution.
#' @param n Number of draws.
#' @inheritParams sgg
#' @return Random variates.
rgg <- function(n, q, sigma, lambda) {
  validate_gg_parameters(q, sigma, lambda)
  if (!is.numeric(n) || is.complex(n) || length(n) != 1L ||
      !is.finite(n) || n < 0 || n > .Machine$integer.max ||
      n != as.integer(n)) {
    stop("n must be a non-negative integer.", call. = FALSE)
  }
  if (n == 0) return(numeric())

  if (abs(q) < 1e-8) {
    return(stats::rlnorm(n, meanlog = -log(lambda), sdlog = sigma))
  }
  w <- stats::rgamma(n, shape = 1 / q^2, rate = 1)
  exp((sigma / q) * (log(q^2) + log(w)) - log(lambda))
}
