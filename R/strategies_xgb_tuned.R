## =============================================================================
## XGboost_class_tuned() -- XGBoost with the learning budget tuned inside every
## call, replacing the fixed-hyperparameter version in function.R.
##
## WHY IT IS SET THIS WAY
## The study repeats the *entire* development process inside every bootstrap
## replicate: TER re-derives its cut-points, MFP re-selects its powers, RCS
## recomputes its knots. XGBoost's model-selection step was the one exempted --
## its hyperparameters were fixed a priori -- which quietly gave it a stability
## advantage the other data-driven strategies were not given. Tuning inside the
## call restores the symmetry.
##
## WHAT VARIES, AND WHY IT IS max_depth AND NOT nrounds
## An earlier version varied nrounds. That turned out to answer the wrong
## question: the learning budget eta * nrounds governs the predicted-risk scale
## directly -- across the five sample sizes the calibration slope moved in the
## direction the selected budget predicted in five cases out of five -- so a
## budget grid mixes a performance effect in with the selection effect and the
## two cannot be separated. Holding nrounds at the published 500 and letting only
## the tree depth be selected isolates the question the paper actually asks:
## does adding a small data-driven selection step, of the kind MFP performs by
## construction, make predictions less stable? The grid is three candidates with
## the published value in the middle, which is about as little tuning as can be
## done while still being tuning.
##
## LEGACY NOTE ON THE OLD ONE-DIMENSIONAL BUDGET GRID
## Diagnostic work on the fixed configuration (output_xgbslope/) showed that its
## calibration slope > 1 is governed by the learning budget: eta * nrounds was
## 0.01 * 500 = 5, which caps the attainable log-odds, so the predicted-risk
## scale stayed pinned at sd(linear predictor) ~ 0.87 at EVERY sample size
## (+/-1.7%) while the ranking improved with n. The slope is essentially the
## ratio of the two. So the budget is the hyperparameter to tune, and a ladder
## over nrounds at fixed eta spans it directly. A wider sweep over depth,
## subsample and so on would cost far more and search dimensions the diagnosis
## did not implicate.
##
## SEED: NOT SET HERE, DELIBERATELY
## The original set.seed(42) inside this function meant subsample = 0.5 and
## colsample_bytree = 0.5 drew from the same RNG stream on every call, so the
## learner's own stochasticity contributed nothing to the measured instability.
## Omitting it lets the function inherit the caller's stream -- run_multiple_bs.R
## and the replication harness both seed per replicate -- so results stay exactly
## reproducible while the stochastic component now varies as it should.
##
## RESAMPLING: 5-fold, not 5x5 repeated
## The previous call did repeatedcv 5x5 over a single candidate, i.e. 25 refits
## that selected nothing. Plain 5-fold over the candidate grid does an actual
## search for a comparable number of resample fits.
##
## SELECTION METRIC: logLoss, NOT ROC
## Tuning on ROC was tried first and selected the SMALLEST budget at every
## sample size -- CV ROC fell monotonically from 0.695 at nrounds = 250 to 0.632
## at 5000 -- because less boosting means less overfitting and therefore better
## ranking. But it also means more compressed predicted risks: the apparent
## calibration slope went from 1.78 (fixed) to 2.07 (ROC-tuned) and sd(linear
## predictor) from 0.865 to 0.646. Tuning on discrimination actively selects
## against calibration, and the optimum sat on the grid boundary, so the grid
## rather than the data was doing the choosing.
## logLoss is a proper scoring rule: it penalises both bad ranking and badly
## scaled probabilities, which is what a study about individual predicted
## probabilities should be selecting on. ROC is still recorded for every
## candidate so the trade-off can be reported.
## =============================================================================

## GROUP-AWARE FOLDS ARE NOT OPTIONAL HERE
## A bootstrap resample contains duplicated rows -- only ~63.2% of it is
## distinct -- so ordinary k-fold CV puts copies of the same patient in both the
## training and the validation fold. Measured on data_01, that leak made the CV
## prefer the largest budget in every one of the first six replicates
## (nrounds 2000) while the development sample, which has no duplicates, chose
## 250. Selecting on a leaky criterion would have made the bootstrap models
## systematically different from the development model, and MAPE -- which is the
## distance between exactly those two -- would have measured the mismatch in
## budget rather than sampling variability.
## Passing `groups` (the row indices the resample was drawn with) forces every
## copy of a patient into the same fold. With no duplicates it reduces to plain
## 5-fold, so the development model and the bootstrap models use one rule.
XGboost_class_tuned <- function(data, target_variable,
                                depth_grid   = c(2, 3, 4),   # published value is 3
                                nrounds_grid = 500,          # held at the published value
                                eta = 0.01,
                                groups = NULL,
                                n_folds = 5) {
  if (!(target_variable %in% colnames(data))) {
    stop("The target variable is not in the data frame.")
  }
  if (!is.factor(data[[target_variable]])) {
    unique_values <- unique(data[[target_variable]])
    if (length(unique_values) != 2) {
      stop("The target variable must have exactly two unique values to be converted to a binary factor.")
    }
    data[[target_variable]] <- factor(data[[target_variable]], labels = c("No", "Yes"))
  }
  if (length(levels(data[[target_variable]])) != 2) {
    stop("The target variable must be a binary factor.")
  }

  predictors <- colnames(data)[colnames(data) != target_variable]
  for (var in predictors) {
    if (!is.numeric(data[[var]]) && !is.factor(data[[var]])) {
      data[[var]] <- as.factor(data[[var]])
    }
  }

  x_data <- data[, predictors, drop = FALSE]
  y_data <- data[[target_variable]]

  ## report both metrics; select on logLoss
  both_summary <- function(data, lev = NULL, model = NULL) {
    c(caret::twoClassSummary(data, lev, model),
      caret::mnLogLoss(data, lev, model))
  }

  if (is.null(groups)) groups <- seq_len(nrow(data))
  stopifnot(length(groups) == nrow(data))
  ug   <- unique(groups)
  fmap <- sample(rep_len(seq_len(n_folds), length(ug)))   # inherits caller's stream
  names(fmap) <- as.character(ug)
  fold <- unname(fmap[as.character(groups)])
  idx_in  <- lapply(seq_len(n_folds), function(k) which(fold != k))
  idx_out <- lapply(seq_len(n_folds), function(k) which(fold == k))

  tune_control <- trainControl(
    index    = idx_in,             # group-aware folds, see the note above
    indexOut = idx_out,
    verboseIter = FALSE,
    classProbs = TRUE,
    summaryFunction = both_summary,
    allowParallel = FALSE          # SLURM grants 2 cpus; caret must not fork
  )

  ## every hyperparameter except nrounds is exactly as in function.R
  grid <- expand.grid(
    nrounds          = nrounds_grid,
    eta              = eta,
    max_depth        = depth_grid,
    gamma            = 0,
    colsample_bytree = 0.5,
    min_child_weight = 1,
    subsample        = 0.5)

  xgb_tune <- train(
    x = x_data, y = y_data,
    trControl = tune_control,
    method    = "xgbTree",
    metric    = "logLoss",
    maximize  = FALSE,             # logLoss is minimised; stated explicitly
    tuneGrid  = grid,
    verbose   = FALSE)

  list(model = xgb_tune,
       predictors_info = summary(xgb_tune),
       ## recorded so the selection itself can be reported: how often each
       ## budget wins is a result, not just bookkeeping
       chosen_max_depth = xgb_tune$bestTune$max_depth,
       chosen_nrounds   = xgb_tune$bestTune$nrounds,
       chosen_eta       = xgb_tune$bestTune$eta,
       cv_results       = xgb_tune$results[, c("max_depth", "nrounds", "eta", "logLoss", "ROC")],
       n_distinct_rows = length(ug))
}
