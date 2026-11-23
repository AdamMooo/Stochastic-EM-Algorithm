# Cure rate models with generalized gamma lifetimes and one covariate x.
# theta = c(b0, b1, q, sigma, lambda); model = "bernoulli" or "poisson".
# GG parameterization: Balakrishnan & Pal (2015), Comput Stat 30, eqs. (9)-(10).
# q > 0: gamma transform;  q = 0: lognormal limit.  Paper eqs. (5)-(6).

gg_surv <- function(y, q, sigma, lambda) {
  if (q == 0) {
    pnorm(log(lambda * y) / sigma, lower.tail = FALSE)
  } else {
    pgamma(q^-2 * (lambda * y)^(q / sigma), shape = q^-2, lower.tail = FALSE)
  }
}

gg_cdf <- function(y, q, sigma, lambda) 1 - gg_surv(y, q, sigma, lambda)

gg_pdf <- function(y, q, sigma, lambda) {
  if (q == 0) {
    dnorm(log(lambda * y) / sigma) / (sigma * y)
  } else {
    z <- q^-2 * (lambda * y)^(q / sigma)
    dgamma(z, shape = q^-2) * z * q / (sigma * y)
  }
}

# Bernoulli: eta = P(susceptible), p0 = 1 - eta.  Poisson: eta = mean of M, p0 = exp(-eta).
eta <- function(x, theta, model) {
  lp <- theta[1] + theta[2] * x
  if (model == "bernoulli") plogis(lp) else exp(lp)
}

cure_rate <- function(x, theta, model) {
  e <- eta(x, theta, model)
  if (model == "bernoulli") 1 - e else exp(-e)
}

Sp <- function(y, x, theta, model) {
  e <- eta(x, theta, model)
  S <- gg_surv(y, theta[3], theta[4], theta[5])
  if (model == "bernoulli") 1 - e + e * S else exp(-e * (1 - S))
}

fp <- function(y, x, theta, model) {
  e <- eta(x, theta, model)
  f <- gg_pdf(y, theta[3], theta[4], theta[5])
  if (model == "bernoulli") e * f else e * f * Sp(y, x, theta, model)
}

# Left truncation at t: P(Y <= y | Y > t) - u, for y > t.
F_trunc <- function(y, t, x, u, theta, model) {
  St <- Sp(t, x, theta, model)
  (St - Sp(y, x, theta, model)) / St - u
}

# One lifetime for a subject entering at t; Inf means cured.
gen_lifetime <- function(t, x, theta, model) {
  u <- runif(1)
  if (u > 1 - cure_rate(x, theta, model) / Sp(t, x, theta, model)) {
    return(Inf)
  }
  uniroot(F_trunc, c(t, t + 1),
    t = t, x = x, u = u, theta = theta, model = model,
    extendInt = "upX", tol = 1e-10
  )$root
}
