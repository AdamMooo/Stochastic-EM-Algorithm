---
tags: [meta]
---

# R packages for the thesis

The current simulator, observed-data likelihood, and SEM S-step use base R;
there is no COM-Poisson dependency and no classical EM implementation.

## Useful packages for later validation and analysis

- **`flexsurv`** — independent reference implementation for checking the
  Generalized Gamma density, survival, and random-number generator.
- **`survival`** — Kaplan-Meier summaries and survival-data utilities.
- **`coda`** — trace, running-mean, autocorrelation, and effective-sample-size
  diagnostics for the future SEM chain.
- **`numDeriv`** — numerical derivatives for likelihood checks and later
  Louis-information standard errors.
- **`ggplot2`** — plots for simulated data and eventual chain diagnostics.

## Workflow

1. Generate Bernoulli and Poisson cure-model data with
   `simulations/run_simulation.R`.
2. Check event/censoring proportions and compare the Generalized Gamma
   functions with `flexsurv`.
3. Implement and validate the SEM M-step, convergence checks, and standard
   errors before running estimator-comparison studies.
