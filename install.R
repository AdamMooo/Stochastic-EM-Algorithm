# Optional packages for validation, plotting, and later SEM diagnostics.
# The current simulation and likelihood code runs with base R only.

pkgs <- c("flexsurv", "survival", "coda", "numDeriv", "ggplot2")

options(repos = c(CRAN = "https://cloud.r-project.org"))

to_install <- setdiff(pkgs, rownames(installed.packages()))
if (length(to_install)) {
  install.packages(to_install)
} else {
  message("All optional packages already installed.")
}

message("Optional package setup complete.")
