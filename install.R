# Run this from the project folder on a new computer: Rscript install.R
# renv restores the exact package versions recorded in renv.lock.
# Inverse-CDF routines can use stats::uniroot; stats ships with R.
if (!requireNamespace("renv", quietly = TRUE)) {
  install.packages("renv", repos = "https://cloud.r-project.org")
}

renv::restore(prompt = FALSE)
