## =============================================================================
## run_all_tasks.R
##
## Runs every task of the fitting stage in sequence. A task is one combination
## of (development sample size, development sample, modelling strategy), and it
## carries out the whole bootstrap inside that development sample.
##
##   number of tasks = N_SIZES x N_REPS x 7
##
## Each task writes one .rds into output/. collect_results.R then turns those
## into the data frames the article's tables and figures are built from.
##
## USAGE
##   Rscript run_all_tasks.R
##   N_SIZES=2 N_REPS=2 N_BOOT=15 Rscript run_all_tasks.R      # a quick check
##
## The full grid is 3,500 tasks and takes a few hundred core-hours. On a cluster
## call run_one_task.R directly, one array element per task, with TASK set to
## the index and N_SIZES, N_REPS, N_BOOT, OUT_DIR and CONSTAB_ROOT set in the
## environment. Results are identical whatever order the tasks run in.
## =============================================================================

source("config.R")
check_packages()

n_tasks <- N_SIZES * N_REPS * 7L
message("CONSTAB fitting stage")
message("  sizes            ", N_SIZES)
message("  samples per size ", N_REPS)
message("  bootstrap draws  ", N_BOOT)
message("  tasks            ", n_tasks)
message("  writing to       ", DIR_OUT, "\n")

if (!file.exists(file.path(PROJECT_DIR, "data.RData"))) {
  stop("data.RData not found in ", PROJECT_DIR, ".\n",
       "  Either place a cohort there, or simulate one:\n",
       "      Rscript R/simulate_cohort.R\n",
       "  The README lists the columns it must have.", call. = FALSE)
}

## Each task runs in its own R process, so a failure in one cannot leave state
## behind in the next. Settings reach the child by being set in this process,
## which the child inherits. They are deliberately not passed through the `env`
## argument of system2(), which is ignored on Windows and would silently run a
## different grid from the one asked for.
Sys.setenv(N_SIZES = N_SIZES, N_REPS = N_REPS, N_BOOT = N_BOOT,
           OUT_DIR = DIR_OUT, CONSTAB_ROOT = PROJECT_DIR)

RSCRIPT <- file.path(R.home("bin"), "Rscript")
LOG <- file.path(DIR_OUT, "last_task.log")

started <- Sys.time()
for (task in seq_len(n_tasks)) {
  Sys.setenv(TASK = task)
  status <- system2(RSCRIPT, c("--vanilla", "run_one_task.R"),
                    stdout = LOG, stderr = LOG)
  if (status != 0) {
    tail_lines <- tryCatch(utils::tail(readLines(LOG, warn = FALSE), 15),
                           error = function(e) character())
    stop("task ", task, " of ", n_tasks, " stopped with status ", status,
         ".\n\n", paste(tail_lines, collapse = "\n"),
         "\n\n  To see the whole message, run that task on its own:\n",
         "      TASK=", task, " N_SIZES=", N_SIZES, " N_REPS=", N_REPS,
         " N_BOOT=", N_BOOT, " Rscript run_one_task.R", call. = FALSE)
  }
  if (task %% 10L == 0L || task == n_tasks) {
    el <- as.numeric(difftime(Sys.time(), started, units = "mins"))
    message(sprintf("  %d/%d tasks   %.1f min elapsed, about %.1f min left",
                    task, n_tasks, el, el / task * (n_tasks - task)))
  }
}

message("\nDone. ", length(list.files(DIR_OUT, "^rep_s.*[.]rds$")),
        " task files in ", DIR_OUT)
message("Next:  Rscript collect_results.R")
