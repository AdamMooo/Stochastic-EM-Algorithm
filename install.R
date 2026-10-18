# install.R
# ---------------------------------------------------------------------------
# One-time package installation for the thesis R project. Run once after
# installing R from CRAN. Idempotent — safe to re-run.
#
# Usage:
#   Rscript install.R
# or from an R session:
#   source("install.R")
# ---------------------------------------------------------------------------

pkgs <- c(
  "renv", "flexsurv", "survival",
  "ggplot2", "dplyr", "tidyr",
  "COMPoissonReg", "numDeriv", "MASS", "knitr"
)

installed <- rownames(installed.packages())
missing   <- setdiff(pkgs, installed)
if (length(missing)) {
  install.packages(missing,
                   repos = "https://cloud.r-project.org")
} else {
  message("All packages already installed.")
}
