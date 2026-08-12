## =============================================================================
## 20_replicate_harness.R
##
## Monte Carlo repetition of the whole CONSTAB development process, so that
## every reported quantity is a summary over independently drawn development
## samples carrying its Monte Carlo standard error (Morris, White & Crowther
## 2019).
##
## ONE SLURM ARRAY TASK = one (sample size, replicate subsample, method).
## Within a task: draw the replicate subsample from the full 19,418-patient
## cohort, fit the development model, run 200 bootstrap replicates, and reduce
## everything to a handful of numbers.
##
## WHY THIS IS A NEW HARNESS AND NOT A RERUN OF batchchunk.sh
## The original wrote every fitted model to its own .rds and had a separate
## stage read all of them back. At the full replication size that would be
## ~560,000 files and several hundred GB, and the I/O would dominate the
## compute. Here every metric is computed inside the loop and the models are
## discarded; each task writes one small .rds.
##
## FIDELITY TO THE ORIGINAL — deliberate, do not "improve" these:
##  * subsampling uses the same createDataPartition() call as
##    "1 generate seven datasets of varying sizes.R", with the same p values.
##    It does not stratify (numeric 0/1 outcome collapses caret's percentile
##    bins to a single stratum) and that is exactly what the original did.
##  * bootstrap draws are sample(nrow(dataset), replace = TRUE) after a seed
##    that is unique per (size, replicate, method, b), mirroring the original
##    where the seed was 42 + the global grid index, so each method drew its own
##    replicates rather than sharing them across methods.
##  * predictions and metrics reproduce 07_extract_prob_v3.R exactly, including
##    the MFP-fallback branch (a stored $transformations means mfp() failed and
##    the object is really a quadratic fit).
##  * B = 200 is unchanged, so MAPE means the same thing it means in the paper.
##
## Failures are counted, never silently dropped -- that was the bug that cost
## two MFP replicates in the submitted analysis.
## =============================================================================

suppressMessages({
  library(CalibrationCurves); library(caret); library(tidyverse)
  library(MASS); library(splines); library(xgboost); library(mfp)
})

## Paths, design constants and seeds all come from config.R, which resolves
## everything relative to the package root. See README.md section 2.
source("config.R")
source("R/strategies.R")
source("R/strategies_rcs.R")
source("R/strategies_xgb.R")
source("R/strategies_xgb_tuned.R")

OUT <- Sys.getenv("OUT_DIR", file.path(PROJECT_DIR, "output"))
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

## ---- design ---------------------------------------------------------------
## p values are the ones in the 2025 subsampling script; they yield exactly
## 437 / 874 / 1748 / 3496 / 8739 out of 19,418.
##
## The fifth size is included for completeness of the design, but carries a
## caveat that must be reported with it: a draw of 8,739 is 45% of the cohort,
## so independently drawn replicates share ~45% of their patients and the
## between-subsample SD is attenuated by sqrt(1 - n/N) ~ 0.74. It therefore
## slightly OVERSTATES stability. At n <= 3,496 the attenuation is <= 9%.
SIZES <- data.frame(
  n = c(437, 874, 1748, 3496, 8739),
  p = c(.0225, .045, .09, .18, .45))

## XGB_FN selects the boosting implementation. Both are the SAME specification
## (500 rounds, eta 0.01, depth 3, subsample and colsample 0.5, no tuning); they
## differ only in whether the fitting call performs the resampling that selects
## nothing. XGboost_class_nocv is the reporting default.
XGB_FN  <- Sys.getenv("XGB_FN", "XGboost_class_nocv")
METHODS <- c("Logistic_Dichotomize", "Logistic_Tertiles", "Logistic_Linear",
             "Logistic_Quadratic", "MFP_Logistic", "RCS_Logistic", XGB_FN)
LABELS  <- c("DIC", "TER", "LIN", "QUA", "MFP", "RCS", "XGB")

N_SIZES <- as.integer(Sys.getenv("N_SIZES", "2"))     # pilot: the two smallest
N_REPS  <- as.integer(Sys.getenv("N_REPS",  "10"))    # pilot: 10 subsamples
B       <- as.integer(Sys.getenv("N_BOOT",  "200"))

## seeds. Replicate 0 is reserved: it is NOT drawn here, because replicate 0 is
## conceptually the original subsample already in data.RData.
SEED_SUB  <- 20260801L
SEED_BOOT <- 900000L

## ---- decode the array index ----------------------------------------------
task <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID",
                              Sys.getenv("TASK", "1")))
n_meth <- length(METHODS)
mi <- ((task - 1L) %% n_meth) + 1L
ri <- (((task - 1L) %/% n_meth) %% N_REPS) + 1L
si <- ((task - 1L) %/% (n_meth * N_REPS)) + 1L
stopifnot(si <= N_SIZES)

method <- METHODS[mi]; label <- LABELS[mi]
n_target <- SIZES$n[si]; p_draw <- SIZES$p[si]

cat("=== 20_replicate_harness ===\n")
cat(sprintf("task %d -> size %d (n=%d), replicate %d, method %s\n",
            task, si, n_target, ri, label))
t_start <- Sys.time()

## ---- draw the replicate subsample ----------------------------------------
load("data.RData")                        # brings in `data` (19,418 x 7)
stopifnot(nrow(data) == 19418, names(data)[1] == "admit")

set.seed(SEED_SUB + 1000L * si + ri)
idx <- caret::createDataPartition(data$admit, p = p_draw, list = FALSE, times = 1)
dataset <- as.data.frame(data[as.vector(idx), ])
n <- nrow(dataset)
y <- dataset$admit
cat(sprintf("drew n=%d (target %d), events=%d (%.4f)\n", n, n_target, sum(y), mean(y)))

## ---- helpers --------------------------------------------------------------
## Applies a fitted strategy object to `newdata`. Mirrors 07_extract_prob_v3.R.
predict_on <- function(mtype, obj, newdata) {
  ## MFP silently falls back to Logistic_Quadratic; trust the object, not the label
  eff <- if (mtype == "MFP_Logistic" && !is.null(obj$transformations))
           "Logistic_Quadratic" else mtype
  if (eff %in% c("MFP_Logistic", "RCS_Logistic", "Logistic_Linear")) {
    as.vector(predict(obj$model, type = "response", newdata = newdata))
  } else if (eff %in% c("Logistic_Quadratic", "Logistic_Dichotomize", "Logistic_Tertiles")) {
    nd <- prepare_data(data = newdata, target_variable = "admit",
                       transformations = obj$transformations)
    as.vector(predict(obj$model, type = "response", newdata = nd))
  } else if (grepl("^XGboost", eff)) {
    as.vector(1 - predict(obj$model$finalModel, type = "prob",
                          newdata = as.matrix(newdata[, -1])))
  } else stop("Unknown model type: ", mtype)
}

metrics <- function(pred, yy) {
  m <- invisible(val.prob.ci.2(pred, yy, smooth = "none",
                               allowPerfectPredictions = TRUE))
  c(auc = unname(m$stats["C (ROC)"]),
    slope = unname(m$stats["Slope"]),
    citl  = unname(m$stats["Intercept"]))
}

## Lightweight versions for the out-of-bag evaluation. val.prob.ci.2 is already
## called twice per bootstrap replicate; a third call would add ~50% to the
## metric cost for no gain. These are the same estimators 13_oob_all.R uses, so
## the OOB numbers here are directly comparable with that analysis.
auc_fast <- function(yy, p) {
  k <- !is.na(p) & !is.na(yy); yy <- yy[k]; p <- p[k]
  n1 <- sum(yy == 1); n0 <- sum(yy == 0)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  r <- rank(p); (sum(r[yy == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
lgt <- function(p) { p <- pmin(pmax(p, 1e-10), 1 - 1e-10); log(p / (1 - p)) }
cal_slope_fast <- function(yy, p) {
  lp <- lgt(p); k <- is.finite(lp) & !is.na(yy)
  if (sum(k) < 10 || length(unique(yy[k])) < 2) return(NA_real_)
  o <- try(unname(coef(glm(yy[k] ~ lp[k], family = binomial))[2]), silent = TRUE)
  if (inherits(o, "try-error")) NA_real_ else o
}
cal_citl_fast <- function(yy, p) {
  lp <- lgt(p); k <- is.finite(lp) & !is.na(yy)
  if (sum(k) < 10 || length(unique(yy[k])) < 2) return(NA_real_)
  o <- try(unname(coef(glm(yy[k] ~ offset(lp[k]), family = binomial))[1]), silent = TRUE)
  if (inherits(o, "try-error")) NA_real_ else o
}

## ---- development model ----------------------------------------------------
t_dev <- Sys.time()
## XGboost_class_tuned selects its budget inside the call; on a development
## sample there are no duplicated rows so ordinary folds are already correct.
dev_obj  <- do.call(method, list(dataset, "admit"))
pred_dev <- predict_on(method, dev_obj, dataset)
m_dev    <- metrics(pred_dev, y)
dev_secs <- as.numeric(difftime(Sys.time(), t_dev, units = "secs"))
cat(sprintf("dev model fitted in %.1fs  auc=%.4f slope=%.4f citl=%.4f\n",
            dev_secs, m_dev["auc"], m_dev["slope"], m_dev["citl"]))

## ---- bootstrap loop -------------------------------------------------------
abs_diff <- matrix(NA_real_, nrow = n, ncol = B)
opt <- matrix(NA_real_, nrow = B, ncol = 3,
              dimnames = list(NULL, c("auc", "slope", "citl")))
## Out-of-bag: the bootstrap model scored only on the rows it never drew.
## Free here -- p_og is already the bootstrap model's prediction for every
## individual in this development sample, so the OOB evaluation is an index.
oobm <- matrix(NA_real_, nrow = B, ncol = 3,
               dimnames = list(NULL, c("auc", "slope", "citl")))
oob_frac <- numeric(B)
n_fail <- 0L; fail_msgs <- character(0)
## When the tuned boosting variant is in use, record which budget it selected in
## every replicate. The distribution of that choice IS a result -- it shows how
## much the selected complexity moves with the data -- and it is also the check
## that the group-aware folds are working: a leaky CV picks the grid maximum
## every time.
chosen_nr <- rep(NA_integer_, B)   # the tuned variant's selected max_depth

t_boot <- Sys.time()
for (b in seq_len(B)) {
  ok <- tryCatch({
    set.seed(SEED_BOOT + 1e6 * si + 1e4 * ri + 100 * mi + b)
    bi <- sample(n, replace = TRUE)
    d_bs <- dataset[bi, , drop = FALSE]

    ## A bootstrap resample is only ~63.2% distinct. XGboost_class_tuned needs
    ## the draw indices so that every copy of a patient lands in the same fold;
    ## without them its CV leaks and the largest budget wins every time
    ## (measured: 6 of 6 replicates chose nrounds 2000 versus 250 for the
    ## development sample). No other strategy takes a groups argument.
    fit_bs <- if (identical(method, "XGboost_class_tuned")) {
      XGboost_class_tuned(d_bs, "admit", groups = bi)
    } else do.call(method, list(d_bs, "admit"))
    if (!is.null(fit_bs$chosen_max_depth)) chosen_nr[b] <- fit_bs$chosen_max_depth

    p_bs <- predict_on(method, fit_bs, d_bs)      # bootstrap model, bootstrap sample
    p_og <- predict_on(method, fit_bs, dataset)   # bootstrap model, this replicate

    m_bs <- metrics(p_bs, d_bs$admit)
    m_og <- metrics(p_og, y)

    opt[b, ] <- m_bs - m_og
    abs_diff[, b] <- abs(p_og - pred_dev)

    ## out-of-bag evaluation of this replicate
    oob <- setdiff(seq_len(n), unique(bi))
    oob_frac[b] <- length(oob) / n
    if (length(oob) >= 10 && length(unique(y[oob])) == 2) {
      oobm[b, "auc"]   <- auc_fast(y[oob], p_og[oob])
      oobm[b, "slope"] <- cal_slope_fast(y[oob], p_og[oob])
      oobm[b, "citl"]  <- cal_citl_fast(y[oob], p_og[oob])
    }
    TRUE
  }, error = function(e) {
    fail_msgs <<- c(fail_msgs, sprintf("b=%d: %s", b, conditionMessage(e)))
    FALSE
  })
  if (!ok) n_fail <- n_fail + 1L
  if (b %% 50 == 0) cat(sprintf("  b=%d  elapsed %.1f min\n", b,
      as.numeric(difftime(Sys.time(), t_boot, units = "mins"))))
}
boot_secs <- as.numeric(difftime(Sys.time(), t_boot, units = "secs"))

## ---- reduce ---------------------------------------------------------------
## MAPE per individual = mean over bootstrap replicates (the Riley & Collins
## convention, and what Figures 1-3 and Table S2 use).
mape <- rowMeans(abs_diff, na.rm = TRUE)

## ---- .632+ for the AUC ------------------------------------------------------
## Efron & Tibshirani. The apparent value is the development model on its own
## data; gamma = 0.5 is the no-information AUC; R is the relative overfitting
## rate. Everything here is a MEAN over replicates because the estimator is
## derived from expectations -- a median would not satisfy the derivation.
## Reported for the AUC only: for a ML-fitted glm the apparent slope is exactly
## 1 and the apparent CITL exactly 0 by the score equations, so there is nothing
## informative to blend toward, and CITL's no-information value is itself ~0 so
## R divides by zero. OOB slope and CITL are still reported, just not blended.
auc_app <- unname(m_dev["auc"])
auc_oob <- mean(oobm[, "auc"], na.rm = TRUE)
R_overfit <- min(max((auc_app - auc_oob) / (auc_app - 0.5), 0), 1)
w632 <- 0.632 / (1 - 0.368 * R_overfit)
auc_632plus <- (1 - w632) * auc_app + w632 * auc_oob

out <- data.frame(
  size_idx = si, n_target = n_target, n = n, replicate = ri,
  method = label, method_fn = method,
  event_rate = mean(y), n_events = sum(y),
  B = B, n_failed = n_fail,
  ## Stability. Table S2 reports median_mape with the 2.5th-97.5th percentiles
  ## across individuals; mean_mape is computed by stage 8 but never reported.
  prop_mape_le5 = mean(mape <= 0.05),
  median_mape   = median(mape),
  p25_mape      = unname(quantile(mape, 0.025)),
  p975_mape     = unname(quantile(mape, 0.975)),
  mean_mape     = mean(mape),
  sd_mape       = sd(mape),
  ## apparent
  dev_auc = m_dev["auc"], dev_slope = m_dev["slope"], dev_citl = m_dev["citl"],
  ## Optimism-corrected. BOTH estimators, because they are not the same thing
  ## and the paper does not report the one its Methods section describes:
  ##   *_mean   = apparent - mean(optimism)          Harrell's standard, and what
  ##              Methods paragraph 37 describes ("the average optimism ...
  ##              was subtracted"). Stage 8 computes this as mean_corrected_*
  ##              but does not export it.
  ##   *_median = median over replicates of (apparent - optimism_b)
  ##              This is what stage 8 exports as corrected_* and what Table S2
  ##              and the Results text actually report. Verified:
  ##              it matches all 36 published cells at n=437 and n=874, whereas
  ##              the mean-based version does not.
  ## Because dev_* is constant across replicates, median(dev - opt_b)
  ## = dev - median(opt_b), which is how it is written here.
  corrected_auc_mean     = unname(m_dev["auc"]   - mean(opt[, "auc"],   na.rm = TRUE)),
  corrected_slope_mean   = unname(m_dev["slope"] - mean(opt[, "slope"], na.rm = TRUE)),
  corrected_citl_mean    = unname(m_dev["citl"]  - mean(opt[, "citl"],  na.rm = TRUE)),
  corrected_auc_median   = unname(m_dev["auc"]   - median(opt[, "auc"],   na.rm = TRUE)),
  corrected_slope_median = unname(m_dev["slope"] - median(opt[, "slope"], na.rm = TRUE)),
  corrected_citl_median  = unname(m_dev["citl"]  - median(opt[, "citl"],  na.rm = TRUE)),
  ## percentile bounds across replicates, as Table S2 reports them
  p25_corrected_auc   = unname(m_dev["auc"]   - quantile(opt[, "auc"],   .975, na.rm = TRUE, names = FALSE)),
  p975_corrected_auc  = unname(m_dev["auc"]   - quantile(opt[, "auc"],   .025, na.rm = TRUE, names = FALSE)),
  p25_corrected_slope = unname(m_dev["slope"] - quantile(opt[, "slope"], .975, na.rm = TRUE, names = FALSE)),
  p975_corrected_slope= unname(m_dev["slope"] - quantile(opt[, "slope"], .025, na.rm = TRUE, names = FALSE)),
  p25_corrected_citl  = unname(m_dev["citl"]  - quantile(opt[, "citl"],  .975, na.rm = TRUE, names = FALSE)),
  p975_corrected_citl = unname(m_dev["citl"]  - quantile(opt[, "citl"],  .025, na.rm = TRUE, names = FALSE)),
  ## binomial CI on the stability proportion, as Table S2 reports it
  prop_mape_le5_lcl = unname(binom.test(sum(mape <= 0.05), n)$conf.int[1]),
  prop_mape_le5_ucl = unname(binom.test(sum(mape <= 0.05), n)$conf.int[2]),
  ## alternative internal-validation estimators for the AUC
  auc_apparent = auc_app,
  auc_oob      = auc_oob,
  auc_632plus  = auc_632plus,
  R_overfit    = R_overfit,
  ## out-of-bag calibration, reported but not blended (see note above)
  slope_oob = mean(oobm[, "slope"], na.rm = TRUE),
  citl_oob  = mean(oobm[, "citl"],  na.rm = TRUE),
  ## sanity: the expected out-of-bag fraction is 1 - (1 - 1/n)^n -> 0.368
  oob_fraction = mean(oob_frac),
  n_oob_usable = sum(!is.na(oobm[, "auc"])),
  ## tuned variant only; NA otherwise
  chosen_depth_median = if (all(is.na(chosen_nr))) NA_real_ else median(chosen_nr, na.rm = TRUE),
  chosen_depth_min    = if (all(is.na(chosen_nr))) NA_real_ else min(chosen_nr, na.rm = TRUE),
  chosen_depth_max    = if (all(is.na(chosen_nr))) NA_real_ else max(chosen_nr, na.rm = TRUE),
  chosen_depth_n3     = sum(chosen_nr == 3, na.rm = TRUE),
  ## timing, for costing the full run
  dev_secs = dev_secs, boot_secs = boot_secs,
  secs_per_fit = boot_secs / B,
  row.names = NULL)

## Save the raw per-bootstrap matrices alongside the summary. ~10 KB per task,
## ~35 MB over the whole design, and it means any future summary -- a different
## central estimate, different percentiles, a different internal-validation
## estimator -- can be computed without re-running 560,000 model fits. Two
## re-runs were already needed because a column had not been anticipated.
##   opt  : B x 3, per-replicate optimism (bootstrap minus original) for
##          AUC / slope / CITL. Corrected values are dev metric minus these.
##   oobm : B x 3, the same three metrics from the bootstrap model scored only
##          on the rows it never drew.
##   mape : length n, per-individual MAPE. This is what Figure 4 plots and what
##          the >=90% criterion is applied to.
saveRDS(list(summary = out, mape = mape, opt = opt, oob = oobm,
             dev_metrics = m_dev, chosen_depth = chosen_nr, failures = fail_msgs),
        file.path(OUT, sprintf("rep_s%d_r%03d_%s.rds", si, ri, label)))

cat("\n--- result ---\n")
print(out[, c("n", "replicate", "method", "prop_mape_le5", "median_mape",
              "auc_apparent", "corrected_auc_mean", "auc_632plus", "auc_oob",
              "R_overfit", "corrected_slope_mean", "slope_oob",
              "oob_fraction", "n_failed", "secs_per_fit")])
if (!all(is.na(chosen_nr))) { cat("
depth selected across the ", B, " bootstrap replicates:
", sep = "")
                             print(table(max_depth = chosen_nr)) }
if (n_fail > 0) { cat("\nFAILURES (", n_fail, "):\n"); cat(head(fail_msgs, 5), sep = "\n") }
cat(sprintf("\ntotal wall %.1f min\n",
            as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
