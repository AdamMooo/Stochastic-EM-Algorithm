# Cure rate models with generalized gamma lifetimes and one covariate x.
# theta = c(b0, b1, q, sigma, lambda); model = "bernoulli" or "poisson".
# GG parameterization follows Balakrishnan & Pal (2015).
# q > 0: gamma transform;  q = 0: lognormal limit.

# GG survival function (paper eq. 5-6).
gg_surv <- function(y, q, sigma, lambda) {
  if (q == 0) {
    pnorm(log(lambda * y) / sigma, lower.tail = FALSE)
  } else {
    pgamma(q^-2 * (lambda * y)^(q / sigma), shape = q^-2, lower.tail = FALSE)
  }
}

# GG CDF.
gg_cdf <- function(y, q, sigma, lambda) 1 - gg_surv(y, q, sigma, lambda)

# GG density (paper eq. 5-6).
gg_pdf <- function(y, q, sigma, lambda) {
  if (q == 0) {
    dnorm(log(lambda * y) / sigma) / (sigma * y)
  } else {
    z <- q^-2 * (lambda * y)^(q / sigma)
    dgamma(z, shape = q^-2) * z * q / (sigma * y)
  }
}

# Link function eta(x) for each model (paper eq. 7, 9).
# Bernoulli: eta = P(susceptible).  Poisson: eta = mean number of causes.
eta <- function(x, theta, model) {
  lp <- theta[1] + theta[2] * x
  if (model == "bernoulli") plogis(lp) else exp(lp)
}

# Cure rate p0(x) for a subject with covariate x.
cure_rate <- function(x, theta, model) {
  e <- eta(x, theta, model)
  if (model == "bernoulli") 1 - e else exp(-e)
}

# Population survival function Sp(y) (paper eq. 8, 10).
Sp <- function(y, x, theta, model) {
  e <- eta(x, theta, model)
  S <- gg_surv(y, theta[3], theta[4], theta[5])
  if (model == "bernoulli") 1 - e + e * S else exp(-e * (1 - S))
}

# Population density fp(y) (paper eq. 8, 10 differentiated).
fp <- function(y, x, theta, model) {
  e <- eta(x, theta, model)
  f <- gg_pdf(y, theta[3], theta[4], theta[5])
  if (model == "bernoulli") e * f else e * f * Sp(y, x, theta, model)
}

# Conditional CDF for left truncation at t, used by gen_lifetime.
F_trunc <- function(y, t, x, u, theta, model) {
  St <- Sp(t, x, theta, model)
  (St - Sp(y, x, theta, model)) / St - u
}

# Draw one lifetime for a subject entering at time t. Returns Inf if cured.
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
