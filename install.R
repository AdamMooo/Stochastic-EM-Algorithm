# Run this from the project folder on a new computer: Rscript install.R
# renv restores the exact package versions recorded in renv.lock.
# Inverse-CDF routines can use stats::uniroot; stats ships with R.
if (!requireNamespace("renv", quietly = TRUE)) {
  install.packages("renv", repos = "https://cloud.r-project.org")
}

# Editor support (VS Code R extension) runs helper R processes outside renv,
# so jsonlite and languageserver must also live in the user library.
user_lib <- Sys.getenv("R_LIBS_USER")
dir.create(user_lib, recursive = TRUE, showWarnings = FALSE)
editor_pkgs <- c("jsonlite", "languageserver")
missing_pkgs <- editor_pkgs[!vapply(editor_pkgs, function(p) {
  nzchar(system.file(package = p, lib.loc = user_lib))
}, logical(1))]
if (length(missing_pkgs) > 0) {
  install.packages(missing_pkgs, lib = user_lib,
                   repos = "https://cloud.r-project.org")
}

renv::restore(prompt = FALSE)
