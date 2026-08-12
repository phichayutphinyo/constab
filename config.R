## =============================================================================
## config.R
##
## Every path in this repository is resolved relative to the folder holding
## this file, so nothing has to be edited to run it from somewhere else. Set
## CONSTAB_ROOT if you would rather run from another working directory.
## =============================================================================

PROJECT_DIR <- Sys.getenv("CONSTAB_ROOT", unset = "")
if (!nzchar(PROJECT_DIR)) PROJECT_DIR <- getwd()
PROJECT_DIR <- normalizePath(PROJECT_DIR, winslash = "/", mustWork = TRUE)

DIR_R       <- file.path(PROJECT_DIR, "R")
DIR_OUT     <- file.path(PROJECT_DIR, "output")
DIR_RESULTS <- file.path(PROJECT_DIR, "results")
for (d in c(DIR_OUT, DIR_RESULTS)) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
}

## ---- the grid ---------------------------------------------------------------
## Reduce any of these to get a shorter run. They are read from the environment
## so no file has to be edited.
##
##   N_SIZES  how many of the five development sample sizes to cover
##   N_REPS   how many development samples to draw at each size
##   N_BOOT   how many bootstrap resamples inside each development sample
##
## The article used N_SIZES=5, N_REPS=100, N_BOOT=200: 3,500 development models
## and 700,000 bootstrap models.
N_SIZES <- as.integer(Sys.getenv("N_SIZES", "5"))
N_REPS  <- as.integer(Sys.getenv("N_REPS",  "100"))
N_BOOT  <- as.integer(Sys.getenv("N_BOOT",  "200"))

## ---- seeds ------------------------------------------------------------------
## Seeds are derived from the tuple (size, repetition, method, bootstrap index)
## rather than from position in the run. A shortened run therefore reproduces
## exactly the same numbers for the tasks it does cover.
SEED_SUB  <- 20260801L
SEED_BOOT <- 900000L

## ---- packages ---------------------------------------------------------------
REQUIRED_PACKAGES <- c("MASS", "splines", "mfp", "xgboost", "caret",
                       "CalibrationCurves", "dplyr")

check_packages <- function(pkgs = REQUIRED_PACKAGES) {
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) {
    stop("The following packages are required but not installed:\n  ",
         paste(missing, collapse = ", "),
         "\nInstall them and run again. This code never installs anything ",
         "on your behalf.", call. = FALSE)
  }
  invisible(TRUE)
}
