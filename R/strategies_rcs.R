## RCS_Logistic() — restricted cubic splines for the continuous predictors.
##
## Kept in its own file so that function.R stays byte-identical to the version
## the original 6,000 fits were produced with. Source both when fitting:
##   source("R/strategies.R"); source("R/strategies_rcs.R")
##
## Design choices, to mirror the other six strategies:
##  * 3 knots at the 10th / 50th / 90th percentiles (Harrell's placement), giving
##    2 df per predictor = 12 parameters — the same budget as QUA and TER, and
##    consistent with the paper's "maximum of two parameters per predictor"
##    sample-size rationale.
##  * Knots are recomputed from whatever sample is passed in. In the bootstrap
##    loop that means each replicate places its own knots, exactly as MFP
##    re-selects its powers each replicate. Fixing the knots across replicates
##    would understate instability.
##  * splines::ns() is used rather than rms::rcs() because ns() registers a
##    makepredictcall method: the fitted terms carry the original knots, so
##    predict(fit, newdata = ...) re-uses them. rms::rcs() inside a plain glm()
##    would recompute knots from newdata, which silently gives wrong predictions.
##
## Returns the same shape as the other strategies: $model plus a details frame,
## with $knots added so the placement can be inspected afterwards.

RCS_Logistic <- function(data, target_variable, n_knots = 3) {

  if (!requireNamespace("splines", quietly = TRUE)) {
    stop("The 'splines' package is required.")
  }
  if (!(target_variable %in% colnames(data))) {
    stop("The target variable is not in the data frame.")
  }

  # Convert target variable to a binary factor if not already
  if (!is.factor(data[[target_variable]])) {
    unique_values <- unique(data[[target_variable]])
    if (length(unique_values) != 2) {
      stop("The target variable must have exactly two unique values to be converted to a binary factor.")
    }
    data[[target_variable]] <- factor(data[[target_variable]])
  }
  if (length(levels(data[[target_variable]])) != 2) {
    stop("The target variable must be a binary factor.")
  }

  predictors <- colnames(data)[colnames(data) != target_variable]

  ## Harrell's recommended knot quantiles
  qs <- switch(as.character(n_knots),
               "3" = c(.10, .50, .90),
               "4" = c(.05, .35, .65, .95),
               "5" = c(.05, .275, .50, .725, .95),
               stop("n_knots must be 3, 4 or 5"))

  knots <- list()
  terms <- character(0)

  for (v in predictors) {
    x <- data[[v]]
    if (!is.numeric(x)) {
      ## non-numeric predictors enter as factors, no spline
      data[[v]] <- as.factor(x)
      terms <- c(terms, v)
      next
    }
    k <- unname(stats::quantile(x, qs, na.rm = TRUE))
    ## Tied quantiles would make ns() singular; fall back to a linear term.
    if (anyDuplicated(k) > 0 || length(unique(k)) < n_knots) {
      warning("tied knots for '", v, "' - entering it linearly")
      terms <- c(terms, v)
      next
    }
    knots[[v]] <- k
    inner <- k[-c(1, length(k))]
    terms <- c(terms, sprintf(
      "splines::ns(%s, knots = c(%s), Boundary.knots = c(%s, %s))",
      v,
      paste(format(inner, digits = 15), collapse = ", "),
      format(k[1], digits = 15), format(k[length(k)], digits = 15)))
  }

  formula <- stats::as.formula(paste(target_variable, "~", paste(terms, collapse = " + ")))
  fit <- stats::glm(formula = formula, family = binomial, data = data)

  coefficients <- summary(fit)$coefficients
  predictors_info_df <- data.frame(
    Predictor = rownames(coefficients),
    Estimate  = coefficients[, "Estimate"],
    Std_Error = coefficients[, "Std. Error"],
    P_Value   = coefficients[, "Pr(>|z|)"],
    stringsAsFactors = FALSE
  )

  return(list(
    model           = fit,
    predictors_info = predictors_info_df,
    knots           = knots,
    n_knots         = n_knots
  ))
}
