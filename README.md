# Cure Rate SEM

A Stochastic EM algorithm for the Bernoulli and Poisson cure rate models with
Generalized Gamma lifetimes, following Davies, Pal & Siddiqua (2021).

## Background

Both models share the same Generalized Gamma cause-specific lifetime with
parameters `q` (shape, real), `sigma > 0` (scale), and `lambda > 0` (rate).

**Bernoulli mixture model.** Each subject is cured with probability `p0`;
otherwise one cause has a Generalized Gamma lifetime.

> S_pop(y) = p0 + (1 - p0) · S0(y)

**Poisson promotion-time model.** The number of competing causes is
`M ~ Poisson(theta)`. A subject is cured when M = 0, so the cure fraction is
`exp(-theta)`. The event time is the minimum of the M cause-specific lifetimes.

> S_pop(y) = exp(−theta · (1 − S0(y)))

## Repository layout

```
R/
  gen_gamma.R         Generalized Gamma density, survival, and sampler
  cure_model.R        Population survival/density and observed-data log-likelihood
  sem_algorithm.R     SEM S-step: posterior draw of latent cure status / cause counts
simulations/
  run_simulation.R    Reproducible right-censored dataset generation
tests/
  test_simulation.R   Correctness checks (run from the project root)
outputs/              Generated RDS files (git-ignored)
data/                 External datasets (git-ignored)
analysis/             Analysis scripts (git-ignored)
```

## Quick start

Open the project folder in VS Code (an R terminal opens automatically), then from the project root:

```r
source("simulations/run_simulation.R")

bernoulli <- simulate_cure_data(
  n = 200, model = "bernoulli",
  cure_prob = 0.30, q = 1, sigma = 0.8, lambda = 0.5,
  censoring_rate = 0.3, seed = 1
)

poisson <- simulate_cure_data(
  n = 200, model = "poisson",
  theta = 1, q = 1, sigma = 0.8, lambda = 0.5,
  censoring_rate = 0.3, seed = 2
)
```

Each result is a data frame with `y` (observed follow-up time) and `delta`
(1 = event, 0 = censored). Pass `keep_latent = TRUE` to also return the
latent cure status, cause counts, and true event/censoring times.

## SEM S-step

The stochastic E-step draws the latent variables from their posterior given
current parameters. For the Bernoulli model it returns a logical vector
`cured`; for the Poisson model it returns a non-negative integer vector
`causes`.

```r
source("R/sem_algorithm.R")

params_bern <- list(cure_prob = 0.3, q = 1, sigma = 0.8, lambda = 0.5)
draw <- sem_s_step(bernoulli, params_bern, model = "bernoulli")
draw$cured  # logical vector, length n

params_pois <- list(theta = 1, q = 1, sigma = 0.8, lambda = 0.5)
draw <- sem_s_step(poisson, params_pois, model = "poisson")
draw$causes  # integer vector, length n
```

## Observed-data log-likelihood

```r
source("R/cure_model.R")

loglik_cure(params_bern, bernoulli, model = "bernoulli")
loglik_cure(params_pois, poisson,   model = "poisson")
```

## Running tests

```r
source("tests/test_simulation.R")
```

## Dependencies

The simulation, likelihood, and S-step use base R only. The packages listed in
`DESCRIPTION` (`flexsurv`, `coda`, `numDeriv`, `ggplot2`, `survival`) are for
later validation and analysis. Install them with:

```r
source("install.R")
```

## References

- Davies, K., Pal, S., & Siddiqua, P. (2021). Stochastic EM algorithm for
  generalized exponential cure rate model and an empirical study.
  *Journal of Applied Statistics*, 48(12), 2224–2238.
- Davies, K., Pal, S., & Siddiqua, P. (2019). Cure rate model with the
  generalized exponential distribution. *Statistics in Medicine*.
- Balakrishnan, N., & Pal, S. (2012). EM algorithm-based likelihood estimation
  for some cure rate models. *Journal of Statistical Theory and Practice*, 6(4).
- Rodrigues, J., et al. (2009). On the unification of long-term survival models.
  *Statistics & Probability Letters*, 79(6), 753–759.
