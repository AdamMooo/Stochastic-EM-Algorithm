# Run this after opening cure-rate-sem.Rproj on a new computer.
# renv restores the exact package versions recorded in renv.lock.
# Inverse-CDF routines can use stats::uniroot; stats ships with R.
if (!requireNamespace("renv", quietly = TRUE)) {
  install.packages("renv", repos = "https://cloud.r-project.org")
}

renv::restore(prompt = FALSE)
