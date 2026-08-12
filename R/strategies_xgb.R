## =============================================================================
## XGboost_class_nocv() -- identical to XGboost_class() in function.R except
## that the fitting call no longer performs resampling.
##
## WHY
## The original wraps caret::train() in 5-fold cross-validation repeated 5
## times over a tuneGrid containing ONE row. It therefore selects nothing: it
## fits the same configuration 25 times, discards the results, and fits once
## more on the full data. Since the Methods section states that no tuning was
## performed, the code should say so too -- particularly as it is being
## deposited alongside the paper.
##
## WHAT THIS CHANGES, MEASURED NOT ASSUMED (27_xgb_nocv_compare.R)
## Dropping the resampling does not change the specification, but it does change
## where the random stream stands when the final model is fitted, so subsample
## = 0.5 and colsample_bytree = 0.5 see different rows and columns. Individual
## predicted probabilities move by up to 0.084. The reported summaries barely
## move, because they average over 437 to 8,739 individuals:
##
##      largest change over all five sample sizes
##      proportion with MAPE <= 5%   0.006
##      median MAPE                  0.0008
##      corrected AUC                0.005
##      corrected CITL               0.004
##      corrected calibration slope  0.053   (at n = 437 only; 1.064 -> 1.039,
##                                            which moves that one cell into the
##                                            0.95-1.05 band. At n >= 1,748,
##                                            where the Results text quotes the
##                                            slope, the change is <= 0.012.)
##
## It is also about 26 times faster, which is why 25 discarded fits per model
## were worth removing rather than documenting.
##
## function.R is NOT edited: it is the file that produced the originally
## submitted results and stays byte-identical for provenance. This function is
## selected explicitly via the XGB_FN environment variable.
## =============================================================================

XGboost_class_nocv <- function(data, target_variable) {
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

  ## no resampling: one configuration, fitted once
  tune_control <- trainControl(method = "none", classProbs = TRUE)

  ## seeded exactly where XGboost_class() seeds, so the two differ only in the
  ## presence of the discarded resampling
  set.seed(42)

  xgb_tune <- train(
    x = x_data,
    y = y_data,
    trControl = tune_control,
    method    = "xgbTree",
    tuneGrid  = expand.grid(
      nrounds          = 500,
      eta              = 0.01,
      max_depth        = 3,
      gamma            = 0,
      colsample_bytree = 0.5,
      min_child_weight = 1,
      subsample        = 0.5),
    verbose = FALSE)

  list(model = xgb_tune, predictors_info = NULL)
}
