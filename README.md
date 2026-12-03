# Cure Rate Models — STATS 4T06

Undergraduate honours thesis (McMaster, STATS 4T06). Bernoulli (mixture) and
Poisson (promotion-time) cure rate models with Generalized Gamma lifetimes and
one covariate `x`.

## Where the project is right now

Only the model definitions and a single left-truncated lifetime generator.
Nothing beyond that is implemented yet — no likelihood, no estimator (SEM or
otherwise), no simulation study, no plots. Future stages will be added as the
paper progresses.

`R/models.R` is the only runnable file. It contains:

- `gg_surv`, `gg_cdf`, `gg_pdf` — Generalized Gamma in the Balakrishnan & Pal
  (2015) parameterization (`q > 0`, `sigma > 0`, `lambda > 0`).
- `eta`, `cure_rate` — link and cure fraction for either model.
- `Sp`, `fp` — population survival and density for either model.
- `F_trunc`, `gen_lifetime` — one left-truncated lifetime for a subject
  entering at time `t`. `Inf` means cured.

Parameter vector: `theta = c(b0, b1, q, sigma, lambda)`.
Model argument: `"bernoulli"` or `"poisson"`.

The Poisson link is currently `exp(b0 + b1 * x)` with a `TODO` to confirm with
the supervisor.

## Reproducing the environment

The project uses `renv` to pin exact package versions in `renv.lock`. Packages
are not needed by `R/models.R` itself (base R only) but are kept for later
validation, diagnostics, and plotting work:

- `flexsurv` — reference Generalized Gamma implementation for cross-checks.
- `survival` — Kaplan-Meier and standard survival tooling.
- `numDeriv` — numerical gradients and Hessians.
- `coda` — MCMC diagnostics (if the estimator path needs them).
- `ggplot2` — plots.

On a new machine, from the project root:

```r
Rscript install.R
```

This restores every package at the version recorded in `renv.lock`. It also
installs `jsonlite` and `languageserver` into the user R library, because the
VS Code R extension starts helper R processes that do not load renv.

## Usage

Open the project in VS Code (the R terminal starts automatically via
`.Rprofile`), then from the project root:

```r
source("R/models.R")

theta <- c(b0 = -0.5, b1 = 0.3, q = 1, sigma = 0.8, lambda = 0.5)

Sp(1, x = 0, theta, model = "bernoulli")
Sp(1, x = 0, theta, model = "poisson")

set.seed(1)
gen_lifetime(t = 0.1, x = 0, theta = theta, model = "bernoulli")
```

## Repository layout

```
R/models.R             Model definitions and one left-truncated lifetime draw
DESCRIPTION            Package metadata (project is managed as an R package)
renv/, renv.lock       Pinned package environment
install.R              One-shot environment restore
.Rprofile, .Renviron   renv activation
analysis/              Analysis scripts (future, git-ignored contents)
data/                  External datasets (future, git-ignored contents)
outputs/               Generated figures and tables (future, git-ignored)
simulations/           Simulation scripts (future)
tests/                 Correctness checks (future)
```

## References

- Balakrishnan, N., & Pal, S. (2015). Likelihood estimation for the
  generalized gamma distribution under different censoring schemes.
  *Computational Statistics*, 30, 151–189.
- Davies, K., Pal, S., & Siddiqua, P. (2021). Stochastic EM algorithm for
  generalized exponential cure rate model and an empirical study.
  *Journal of Applied Statistics*, 48(12), 2224–2238.
- Rodrigues, J., et al. (2009). On the unification of long-term survival
  models. *Statistics & Probability Letters*, 79(6), 753–759.
