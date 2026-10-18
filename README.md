# cure-rate-sem

R code for Adam Morris's senior thesis: **A Stochastic EM Algorithm for the COM-Poisson Cure Rate Model with Generalized Gamma Lifetimes** (McMaster, supervised by Katherine Davies).

## Layout

```
Code/
  R/
    com_poisson.R    COM-Poisson pmf, normalising constant, sampler
    gen_gamma.R      Generalized gamma density, survival, sampler
    cure_model.R     s_pop, cure_rate, loglik_cure
    em_algorithm.R   em_cure(data, init, max_iter, tol)
    sem_algorithm.R  sem_cure(data, init, n_iter, burn_in)
  simulations/
    run_simulation.R         single-dataset sanity check
    compare_em_vs_sem.R      full (n, phi, q) x B grid, writes outputs/sim_results.rds
  analysis/
    analyze_results.R        bias/MSE tables + ggplot figures
  outputs/
    figures/   PNG figures
    tables/    CSV summaries
  install.R                   one-time package install
  cure-rate-sem.Rproj
```

## Editor

**Use RStudio.** Install from [posit.co/download/rstudio-desktop](https://posit.co/download/rstudio-desktop/), then double-click `cure-rate-sem.Rproj` to open the project with the correct working directory and settings. RStudio's plot pane, environment viewer, and debugger are the right tools for this project.

VS Code is also configured (`.vscode/` folder) if you want AI assistance (Copilot, Claude) on a specific function — open the `Code/` folder in VS Code with the R extension installed. For day-to-day work, stay in RStudio.

## Reproduction steps

1. Install R from [CRAN](https://cran.r-project.org/) and RStudio from [posit.co](https://posit.co/download/rstudio-desktop/).
2. Open `cure-rate-sem.Rproj` in RStudio. From the R console, run once:
   ```r
   source("install.R")
   ```
3. Smoke test (one dataset, each estimator):
   ```r
   source("simulations/run_simulation.R")
   ```
4. Full simulation study (long-running):
   ```r
   source("simulations/compare_em_vs_sem.R")
   ```
5. Produce figures and summary tables:
   ```r
   source("analysis/analyze_results.R")
   ```

Figures land in `outputs/figures/`, tables in `outputs/tables/`.

## Dependencies

`renv`, `flexsurv`, `survival`, `ggplot2`, `dplyr`, `tidyr`, `COMPoissonReg`, `numDeriv`, `MASS`, `knitr`.
