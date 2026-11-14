---
tags: [meta]
---

# Thesis — Cure Rate Modelling

**Topic:** A Stochastic EM Algorithm for the Bernoulli and Poisson Cure Rate Models with Generalized Gamma Lifetimes.

The current code establishes the data-generation and likelihood foundation.
It does not run classical EM or fit a SEM model yet.

## Model and parameterisation

Both models use the same Generalized Gamma cause-specific lifetime `T`, with
parameters `q`, `sigma > 0`, and rate `lambda > 0`. In `R/gen_gamma.R`,
`(lambda * T)^(q / sigma) / q^2` is Gamma distributed for nonzero `q`; the
`q = 0` limit is lognormal with mean log-time `-log(lambda)` and standard
deviation `sigma`.

- **Bernoulli mixture:** each subject is cured with probability `cure_prob`.
  Otherwise, one cause has a Generalized Gamma lifetime.
- **Poisson promotion-time:** the number of causes is
  `M ~ Poisson(theta)`; a subject is cured exactly when `M = 0`, so the cure
  fraction is `exp(-theta)`. The observed event time is the minimum of the
  `M` cause-specific lifetimes.

The first version uses constant cure probabilities/rates (no covariates) and
independent exponential right-censoring. `censoring_rate` is the exponential
rate, not a target percentage; the observed censoring fraction varies with
the lifetime and cure parameters.

## Layout

```
R/
  gen_gamma.R       Generalized Gamma density, survival, and sampler
  cure_model.R      Bernoulli/Poisson population functions and likelihood
  sem_algorithm.R   SEM posterior latent-variable draw (S-step) only
simulations/
  run_simulation.R  Reproducible dataset generation; no model fitting
outputs/            Generated RDS datasets
```

## Simulate data

Open the project root as the working directory in RStudio, then run:

```r
source("simulations/run_simulation.R")

bernoulli <- simulate_cure_data(
  n = 200, model = "bernoulli",
  cure_prob = 0.30, q = 1, sigma = 0.8, lambda = 0.5,
  censoring_rate = 0.3, seed = 20261114
)

poisson <- simulate_cure_data(
  n = 200, model = "poisson",
  theta = 1, q = 1, sigma = 0.8, lambda = 0.5,
  censoring_rate = 0.3, seed = 20261115
)
```

Each result contains `y` (observed follow-up time) and `delta` (1 = event,
0 = censored). To inspect the generated latent variables as well, set
`keep_latent = TRUE`. To generate and save both example datasets with the
project's default settings, run `source("simulations/run_simulation.R")`
followed by `main()`.

The observed-data log-likelihood is available as
`loglik_cure(params, data, model)`. The posterior latent draw helper
`sem_s_step(data, params, model)` is in place for the later SEM implementation;
it is not a model fitter.

## Dependencies and validation

Data simulation, the likelihood, and the SEM S-step use base R only. The
Generalized Gamma functions are written in `R/gen_gamma.R`; compare them with
an established package implementation before using the model for inference.
There is no EM-versus-SEM simulation or results-analysis script at this stage.
