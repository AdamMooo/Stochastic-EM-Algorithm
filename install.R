# One-time setup — run from the RStudio console inside the cure-rate-sem project.
#
#   source("install.R")
#
# Installs every package the project touches. Safe to re-run; already-installed
# packages are skipped.

pkgs <- c(
  "flexsurv",       # generalized gamma + survival utilities
  "survival",       # Surv() objects, baseline models
  "COMPoissonReg",  # COM-Poisson regression reference implementation
  "ggplot2",        # plots
  "dplyr",          # data wrangling
  "tidyr",          # reshape helpers
  "numDeriv",       # numerical Hessian for standard errors
  "MASS",           # mvrnorm for simulation
  "knitr"           # tables for the thesis
)

options(repos = c(CRAN = "https://cloud.r-project.org"))

to_install <- setdiff(pkgs, rownames(installed.packages()))
if (length(to_install)) {
  install.packages(to_install)
} else {
  message("All packages already installed.")
}

invisible(lapply(pkgs, library, character.only = TRUE))
message("Setup complete.")
