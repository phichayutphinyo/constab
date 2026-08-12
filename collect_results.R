## =============================================================================
## collect_results.R
##
## Turns the per-task files written by the fitting stage into the two data
## frames the article's tables and figures are built from.
##
##   results/task_results.csv     one row per (sample size, development sample,
##                                strategy). Up to N_SIZES x N_REPS x 7 rows;
##                                3,500 for the full grid.
##
##   results/summary_by_cell.csv  one row per (sample size, strategy), so 35
##                                rows for the full grid. Each measure is
##                                summarised across the development samples by
##                                its mean, its 2.5th and 97.5th percentiles,
##                                and its Monte Carlo standard error.
##
## Everything reported in the article is a function of these two files. Nothing
## in either is at the level of an individual patient: a row of the first is one
## fitted model, a row of the second is one cell of a table.
##
## USAGE
##   Rscript collect_results.R
## =============================================================================

source("config.R")

files <- sort(list.files(DIR_OUT, "^rep_s.*[.]rds$", full.names = TRUE))
if (!length(files)) {
  stop("No task files in ", DIR_OUT, ".\n",
       "  Run the fitting stage first:  Rscript run_all_tasks.R", call. = FALSE)
}
message("reading ", length(files), " task files")

## ---- one row per fitted model ----------------------------------------------
rows <- lapply(files, function(f) {
  x <- readRDS(f)
  s <- x$summary
  s$n_individuals <- length(x$mape)
  s
})
task_results <- do.call(rbind, rows)

## Order the strategies as the article does rather than alphabetically.
LEVELS <- c("DIC", "TER", "LIN", "QUA", "RCS", "MFP", "XGB")
task_results$method <- factor(task_results$method,
                              levels = intersect(LEVELS,
                                                 unique(task_results$method)))
task_results <- task_results[order(task_results$n, task_results$method,
                                   task_results$replicate), ]
row.names(task_results) <- NULL

write.csv(task_results, file.path(DIR_RESULTS, "task_results.csv"),
          row.names = FALSE)
message("wrote results/task_results.csv  (", nrow(task_results), " rows, ",
        ncol(task_results), " columns)")

## ---- one row per table cell -------------------------------------------------
## The Monte Carlo standard error of a mean over R independent repetitions is
## sd / sqrt(R). It says how far the reported mean would move if the whole
## study were repeated, which is the quantity a reader needs in order to know
## whether a difference between strategies is real.
mcse <- function(x) stats::sd(x) / sqrt(length(x))

MEASURES <- c(prop_mape_le5       = "proportion of individuals with MAPE <= 5 points",
              median_mape         = "median MAPE across individuals",
              auc_apparent        = "apparent AUC",
              corrected_auc_mean  = "optimism-corrected AUC",
              auc_632plus         = ".632+ AUC",
              auc_oob             = "out-of-bag AUC",
              corrected_slope_mean = "optimism-corrected calibration slope",
              slope_oob           = "out-of-bag calibration slope")
MEASURES <- MEASURES[names(MEASURES) %in% names(task_results)]

cells <- split(task_results, list(task_results$n, task_results$method),
               drop = TRUE)
summary_by_cell <- do.call(rbind, lapply(cells, function(d) {
  base <- data.frame(n = d$n[1], method = as.character(d$method[1]),
                     n_samples = nrow(d), stringsAsFactors = FALSE)
  for (m in names(MEASURES)) {
    v <- d[[m]]
    v <- v[is.finite(v)]
    if (!length(v)) next
    base[[paste0(m, "_mean")]] <- mean(v)
    base[[paste0(m, "_p2.5")]] <- unname(stats::quantile(v, 0.025))
    base[[paste0(m, "_p97.5")]] <- unname(stats::quantile(v, 0.975))
    base[[paste0(m, "_mcse")]] <- mcse(v)
  }
  ## The article's stability criterion: a development sample counts as stable
  ## when at least 90 per cent of its individuals have MAPE <= 5 points.
  base$samples_meeting_criterion <- sum(d$prop_mape_le5 >= 0.90)
  base
}))
summary_by_cell$method <- factor(summary_by_cell$method,
                                 levels = levels(task_results$method))
summary_by_cell <- summary_by_cell[order(summary_by_cell$n,
                                         summary_by_cell$method), ]
row.names(summary_by_cell) <- NULL

write.csv(summary_by_cell, file.path(DIR_RESULTS, "summary_by_cell.csv"),
          row.names = FALSE)
message("wrote results/summary_by_cell.csv  (", nrow(summary_by_cell),
        " rows, ", ncol(summary_by_cell), " columns)")

## ---- what the measures mean, alongside the numbers --------------------------
write.csv(data.frame(column = names(MEASURES), meaning = unname(MEASURES)),
          file.path(DIR_RESULTS, "measure_dictionary.csv"), row.names = FALSE)
message("wrote results/measure_dictionary.csv")

cat("\n--- summary_by_cell ---\n")
show <- c("n", "method", "n_samples", "prop_mape_le5_mean",
          "prop_mape_le5_mcse", "samples_meeting_criterion")
print(utils::head(summary_by_cell[, intersect(show, names(summary_by_cell))],
                  14), row.names = FALSE)
