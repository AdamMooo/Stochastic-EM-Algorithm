# cure-rate-sem

R code for Adam Morris's senior thesis: **A Stochastic EM Algorithm for the COM-Poisson Cure Rate Model with Generalized Gamma Lifetimes** (McMaster, supervised by Katherine Davies).

## How to run

**RStudio:** open `cure-rate-sem.Rproj`.

**VS Code:** open this folder, install the recommended extensions (R, R Debugger, Quarto), and point the R terminal at your local R install.

## First-time setup

R is not yet installed. After installing R from [CRAN](https://cran.r-project.org/):

```r
install.packages(c("renv", "flexsurv", "survival", "ggplot2", "dplyr"))
renv::init()
```

Later contributors:

```r
renv::restore()
```

## Layout

- `R/` — shared functions (`_functions.R`) and model code.
- `simulations/` — simulation study scripts.
- `data/` — raw data (not committed if sensitive).
- `outputs/` — generated figures/tables (ignored by git).
