
Logistic_Linear <- function(data, target_variable) {
  # Validate inputs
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
  
  # Ensure the target variable is binary
  if (length(levels(data[[target_variable]])) != 2) {
    stop("The target variable must be a binary factor.")
  }
  
  # Identify predictor variables (exclude target variable)
  predictors <- colnames(data)[colnames(data) != target_variable]
  
  # Ensure all predictors are either numeric or factor
  for (var in predictors) {
    if (!is.numeric(data[[var]]) && !is.factor(data[[var]])) {
      # Convert non-numeric and non-factor predictors to factors
      data[[var]] <- as.factor(data[[var]])
    }
  }
  
  # Prepare formula for logistic regression
  formula <- as.formula(paste(target_variable, "~", paste(predictors, collapse = " + ")))
  
  # Fit logistic regression model
  fit <- glm(formula = formula, family = binomial, data = data)
  
  # Extract model coefficients
  coefficients <- summary(fit)$coefficients
  
  # Create a summary data frame for all predictors
  predictors_info_df <- data.frame(
    Predictor = rownames(coefficients),
    Estimate = coefficients[, "Estimate"],
    Std_Error = coefficients[, "Std. Error"],
    P_Value = coefficients[, "Pr(>|z|)"],
    stringsAsFactors = FALSE
  )
  
  # Return the logistic regression model and predictor details
  return(list(
    model = fit,
    predictors_info = predictors_info_df
  ))
}




Logistic_Quadratic <- function(data, target_variable) {
  # Validate inputs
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
  
  # Ensure the target variable is binary
  if (length(levels(data[[target_variable]])) != 2) {
    stop("The target variable must be a binary factor.")
  }
  
  # Identify continuous variables
  continuous_vars <- colnames(data)[sapply(data, is.numeric) & colnames(data) != target_variable]
  
  # Define transformations as a list of functions
  transformations <- list()
  for (var in continuous_vars) {
    transformations[[var]] <- list(
      new_var_name = paste0(var, "_squared"),
      transform = function(x) x^2
    )
  }
  
  # Apply transformations to the dataset
  for (var in names(transformations)) {
    transformation <- transformations[[var]]
    data[[transformation$new_var_name]] <- transformation$transform(data[[var]])
  }
  
  # Construct the formula for logistic regression
  predictors <- c(
    continuous_vars, 
    sapply(transformations, function(t) t$new_var_name)
  )
  formula <- as.formula(paste(target_variable, "~", paste(predictors, collapse = " + ")))
  
  # Fit logistic regression model
  fit <- glm(formula = formula, family = binomial, data = data)
  
  # Return the model and transformation details
  return(list(
    model = fit,
    transformations = transformations,
    formula = formula
  ))
}

Logistic_Dichotomize <- function(data, target_variable) {
  # Validate inputs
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
  
  # Ensure the target variable is binary
  if (length(levels(data[[target_variable]])) != 2) {
    stop("The target variable must be a binary factor.")
  }
  
  # Identify continuous and categorical predictor variables
  continuous_vars <- colnames(data)[sapply(data, is.numeric) & colnames(data) != target_variable]
  categorical_vars <- colnames(data)[!sapply(data, is.numeric) & colnames(data) != target_variable]
  
  # Initialize transformations list
  transformations <- list()
  
  # Dichotomize continuous variables at their median
  for (var in continuous_vars) {
    median_value <- median(data[[var]], na.rm = TRUE)
    transformations[[var]] <- list(
      cutpoints = median_value,
      type = "dichotomize"
    )
    data[[var]] <- as.factor(ifelse(data[[var]] > median_value, 1, 0))
  }
  
  # Prepare the formula for logistic regression
  predictors <- c(continuous_vars, categorical_vars)
  formula <- as.formula(paste(target_variable, "~", paste(predictors, collapse = " + ")))
  
  # Fit logistic regression model
  fit <- glm(formula = formula, family = binomial, data = data)
  
  # Extract model coefficients
  coefficients <- summary(fit)$coefficients
  
  # Create a summary data frame for all predictors
  predictors_info_df <- data.frame(
    Predictor = rownames(coefficients),
    Estimate = coefficients[, "Estimate"],
    Std_Error = coefficients[, "Std. Error"],
    P_Value = coefficients[, "Pr(>|z|)"],
    stringsAsFactors = FALSE
  )
  
  # Return the logistic regression model, predictor details, and transformations
  return(list(
    model = fit,
    predictors_info = predictors_info_df,
    transformations = transformations
  ))
}



Logistic_Tertiles <- function(data, target_variable) {
  # Validate inputs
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
  
  # Ensure the target variable is binary
  if (length(levels(data[[target_variable]])) != 2) {
    stop("The target variable must be a binary factor.")
  }
  
  # Identify continuous and categorical predictor variables
  continuous_vars <- colnames(data)[sapply(data, is.numeric) & colnames(data) != target_variable]
  categorical_vars <- colnames(data)[!sapply(data, is.numeric) & colnames(data) != target_variable]
  
  # Initialize transformations list
  transformations <- list()
  
  # Categorize continuous variables into tertiles
  for (var in continuous_vars) {
    # Calculate tertile cutpoints
    cutpoints <- quantile(data[[var]], probs = c(1/3, 2/3), na.rm = TRUE)
    # Ensure cutpoints are unique
    cutpoints <- unique(cutpoints)
    
    # If cutpoints are not unique, add a small offset to resolve ties
    if (length(cutpoints) < 2) {
      cutpoints <- sort(unique(c(data[[var]], cutpoints)))
      cutpoints <- cutpoints[c(2, length(cutpoints) - 1)]
    }
    
    # Store transformation details
    transformations[[var]] <- list(
      cutpoints = cutpoints,
      type = "tertile"
    )
    
    # Create tertile categories
    data[[var]] <- cut(
      data[[var]],
      breaks = c(-Inf, cutpoints, Inf),
      include.lowest = TRUE,
      labels = c("Low", "Medium", "High")
    )
  }
  
  # Prepare the formula for logistic regression
  predictors <- c(continuous_vars, categorical_vars)
  formula <- as.formula(paste(target_variable, "~", paste(predictors, collapse = " + ")))
  
  # Fit logistic regression model
  fit <- glm(formula = formula, family = binomial, data = data)
  
  # Extract model coefficients
  coefficients <- summary(fit)$coefficients
  
  # Create a summary data frame for all predictors
  predictors_info_df <- data.frame(
    Predictor = rownames(coefficients),
    Estimate = coefficients[, "Estimate"],
    Std_Error = coefficients[, "Std. Error"],
    P_Value = coefficients[, "Pr(>|z|)"],
    stringsAsFactors = FALSE
  )
  
  # Return the logistic regression model, predictor details, and transformations
  return(list(
    model = fit,
    predictors_info = predictors_info_df,
    transformations = transformations
  ))
}

MFP_Logistic <- function(data, target_variable, alpha = 0.05, max_degree = 4) {
  # Ensure the mfp package is loaded
  if (!requireNamespace("mfp", quietly = TRUE)) {
    stop("The 'mfp' package is required but not installed. Please install it using install.packages('mfp').")
  }
  
  # Validate inputs
  if (!(target_variable %in% colnames(data))) {
    stop("The target variable is not in the data frame.")
  }
  
  # Identify continuous predictors
  continuous_predictors <- names(Filter(is.numeric, data))
  
  # Prepare formula for mfp
  predictors <- colnames(data)[colnames(data) != target_variable]
  formula <- as.formula(paste(target_variable, "~", 
                              paste(paste0("fp(", predictors, ", df = ", 
                                           max_degree, ")"), collapse = " + ")))
  
  fit <- NULL
  success <- FALSE
  
  tryCatch({
    fit <- mfp(formula = formula, 
               family = binomial, 
               data = data, 
               alpha = alpha, 
               maxits = 20,  # Limit initial iterations
               verbose = TRUE)
    success <- TRUE  # Model converged
  }, error = function(e) {
    message("First attempt failed: ", e$message)
    message("Switching to quadratic logistic regression model...")
    fit <<- Logistic_Quadratic(data, target_variable)
  })
  
  if (!success) {
    return(fit)
  }
  
  # Extract retained predictors and their degrees of freedom
  retained_predictors <- names(fit$coefficients)[-1]  # Exclude the intercept
  retained_info <- lapply(retained_predictors, function(var) {
    term_info <- fit$terms[[var]]  # Fetch term info
    if (!is.null(term_info)) {
      return(term_info$df)  # Extract degrees of freedom if available
    } else {
      return(NA)  # For terms without FP transformations
    }
  })
  
  # Combine predictor names and their degrees of freedom into a data frame
  retained_info_df <- data.frame(
    Predictor = retained_predictors, 
    Degrees_of_Freedom = unlist(retained_info), 
    stringsAsFactors = FALSE
  )
  
  # Count the number of predictors retained
  num_predictors_retained <- length(retained_predictors)
  
  # Return the mfp model, number of predictors retained, and predictor details
  return(list(
    model = fit,
    num_predictors_retained = num_predictors_retained,
    retained_predictors_info = retained_info_df
  ))
}


prepare_data <- function(data, target_variable, transformations) {
  # Ensure the target variable is a factor (if present in the data)
  if (target_variable %in% colnames(data) && !is.factor(data[[target_variable]])) {
    data[[target_variable]] <- factor(data[[target_variable]])
  }
  
  # Apply transformations using the stored formulas
  for (var in names(transformations)) {
    transformation <- transformations[[var]]
    if (!var %in% colnames(data)) {
      stop(paste("Variable", var, "not found in the dataset."))
    }
    
    # Apply the transformation
    if (!is.null(transformation$new_var_name)) {
      data[[transformation$new_var_name]] <- transformation$transform(data[[var]])
    } else if (!is.null(transformation$cutpoints)) {
      # For dichotomization or tertile transformations
      cutpoints <- transformation$cutpoints
      if (transformation$type == "dichotomize") {
        data[[var]] <- as.factor(ifelse(data[[var]] > cutpoints, 1, 0))
      } else if (transformation$type == "tertile") {
        data[[var]] <- cut(
          data[[var]],
          breaks = c(-Inf, cutpoints, Inf),
          include.lowest = TRUE,
          labels = c("Low", "Medium", "High")
        )
      }
    }
  }
  
  return(data)
}

XGboost_class <- function(data, target_variable) {
  # Validate inputs
  if (!(target_variable %in% colnames(data))) {
    stop("The target variable is not in the data frame.")
  }
  
  # Convert target variable to a binary factor if not already
  if (!is.factor(data[[target_variable]])) {
    unique_values <- unique(data[[target_variable]])
    if (length(unique_values) != 2) {
      stop("The target variable must have exactly two unique values to be converted to a binary factor.")
    }
    data[[target_variable]] <- factor(data[[target_variable]], labels = c("No", "Yes"))
  }
  
  # Ensure the target variable is binary
  if (length(levels(data[[target_variable]])) != 2) {
    stop("The target variable must be a binary factor.")
  }
  
  # Identify predictor variables (exclude target variable)
  predictors <- colnames(data)[colnames(data) != target_variable]
  
  # Ensure all predictors are either numeric or factor
  for (var in predictors) {
    if (!is.numeric(data[[var]]) && !is.factor(data[[var]])) {
      data[[var]] <- as.factor(data[[var]])
    }
  }
  
  # Define X and y
  x_data <- data[, predictors, drop = FALSE]
  y_data <- data[[target_variable]]
  
  # Define training control for cross-validation
  tune_control <- trainControl(
    method = "repeatedcv", 
    number = 5, 
    repeats = 5,
    verboseIter = FALSE, 
    classProbs = TRUE, 
    summaryFunction = twoClassSummary,
    allowParallel = TRUE
  )
  
  # Set seed for reproducibility
  set.seed(42)
  
  # Train the model using xgboost with fixed hyperparameters
  xgb_tune <- train(
    x = x_data,
    y = y_data,
    trControl = tune_control,
    method = "xgbTree",
    metric = "ROC",  # Use ROC as the performance metric
    tuneGrid = expand.grid(
      nrounds = 500,
      eta = 0.01,
      max_depth = 3,
      gamma = 0,
      colsample_bytree = 0.5,
      min_child_weight = 1,
      subsample = 0.5
    ),
    verbose = TRUE
  )
  
  return(list(
    model = xgb_tune,
    predictors_info = summary(xgb_tune)
  ))
}
