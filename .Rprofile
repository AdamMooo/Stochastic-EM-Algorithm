local({
  options(
    repos = c(CRAN = "https://cloud.r-project.org"),
    renv.config.auto.snapshot = FALSE,
    renv.config.pak.enabled = FALSE,
    editor = "code --wait"
  )

  if (getRversion() < "4.6.0") {
    message("NOTE: cure-rate-sem expects R >= 4.6.0 (you have ",
            R.version.string, ").")
  }

  if (!requireNamespace("renv", quietly = TRUE)) {
    message("Installing renv for first-time project setup...")
    utils::install.packages("renv")
  }

  renv::load(project = getwd())

  stamp_file <- file.path("renv", ".last_status_check")
  needs_check <- !file.exists(stamp_file) ||
    difftime(Sys.time(), file.info(stamp_file)$mtime, units = "hours") > 24

  if (needs_check) {
    tryCatch({
      status <- renv::status()
      if (!isTRUE(status$synchronized)) {
        message("renv: restoring missing packages from renv.lock...")
        renv::restore(prompt = FALSE)
      }
      file.create(stamp_file)
    }, error = function(e) {
      message("renv auto-restore skipped: ", conditionMessage(e))
    })
  }

  if (interactive()) {
    cat("\n")
    cat("+----------------------------------------------------------+\n")
    cat("|  cure-rate-sem  |  R ", format(getRversion()),
        "  |  renv ACTIVE            |\n", sep = "")
    cat("|  project: ", basename(getwd()),
        strrep(" ", max(0, 46 - nchar(basename(getwd())))), "|\n", sep = "")
    cat("+----------------------------------------------------------+\n\n")
  }
})
