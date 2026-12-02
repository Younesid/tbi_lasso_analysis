# TBI outcome prediction: extended analysis
# Select a CSV with one row per eligible patient. Configure optional columns in Step 1.
# Uses predictor-only imputation and two-stage bootstrap intervals (doi:10.1002/sim.9148).
# Patient-level predictions and bootstrap checkpoints are written locally.

library(mice)
library(dplyr)
library(glmnet)
library(pROC)
library(ggplot2)
set.seed(2016)

# STEP 1: Load and prepare data
input_file <- file.choose()
output_dir <- 'TBI_extended_results'
m <- 10                             # Inspect MI convergence and increase if needed.
maxit <- 10
outer_folds <- 10
inner_folds <- 5
B <- 500                            # First-stage bootstrap samples.
B_inner <- 200                      # Second-stage samples for each first-stage sample.
# These settings require B * (1 + B_inner) bootstrap development runs per model.
# For a quick syntax/run check only, use B=3 and B_inner=2; no CIs are then reported.
classification_threshold <- 0.30     # Exploratory classification threshold.
tuning_measure <- 'auc'              # Original choice; alternative is 'deviance'.
lambda_grid <- 10^seq(0, -4, length.out = 40)

# Optional source columns. Replace NULL with the EXACT column name.
centre_column <- NULL                # e.g. 'Hospital'; centre is not a predictor.
gose_column <- NULL                  # Original GOSE coded 1 through 8.
gcs_column <- NULL                   # Original admission GCS coded 3 through 15.
ct_column <- NULL                    # 0 = no CT, 1 = CT performed, NA = unknown.
route_column <- NULL                 # Symptoms only / code only / both.
stay_column <- NULL                  # Hospital length of stay, separate table.
extra_table1_columns <- character()  # e.g. c('Sex', 'Smoking', 'Marshall').
categorical_columns <- character()   # Numeric-coded categories among these extras.
require_ct <- FALSE                  # Set TRUE only if this is the intended population.
run_followup_weighting <- FALSE      # Optional covariate-dependent follow-up sensitivity.
decision_thresholds <- numeric()     # Set only with a defined clinical action.
screened_n <- NA_integer_            # Fill only from the verified screening register.
ineligible_n <- NA_integer_
anticipated_cs_R2 <- NA_real_        # Independent anticipated R2 for pmsampsize.
candidate_parameters <- 6L           # Include ALL originally considered parameters.

stopifnot(m >= 1, maxit >= 1, B >= 1, B_inner >= 1, classification_threshold > 0,
          classification_threshold < 1, all(lambda_grid > 0))
lambda_grid <- sort(unique(lambda_grid), decreasing = TRUE)
raw_data <- read.csv(input_file, header = TRUE, stringsAsFactors = FALSE,
                     na.strings = c('', 'NA', 'N/A'), check.names = FALSE)
# Remove surrounding spaces and recognize blank cells as missing
raw_data[] <- lapply(raw_data, function(x) {
  if (is.character(x)) {
    x <- trimws(x)
    x[x %in% c("", "NA", "N/A")] <- NA_character_
  }
  x
})

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
save_csv <- function(x, filename) {
  write.csv(x, file.path(output_dir, filename), row.names = FALSE, na = '')
}
required <- c('ID', 'FAV_DEV', 'Age', 'GCS_Classes',
              'Pupils_reactivity_binary', 'Rotterdam_binary', 'Epistaxis_binary',
              centre_column, gose_column, gcs_column, ct_column, route_column,
              stay_column, extra_table1_columns)
if (!all(required %in% names(raw_data))) {
  stop('Missing columns: ', paste(setdiff(required, names(raw_data)), collapse = ', '))
}
if (anyNA(raw_data$ID) || anyDuplicated(raw_data$ID) ||
    any(!nzchar(trimws(as.character(raw_data$ID))))) stop('ID must be complete and unique.')
# Validate BEFORE converting to factors. Unexpected codes must not become NA.
allowed_codes <- list(FAV_DEV = 0:1, GCS_Classes = 0:2,
                      Pupils_reactivity_binary = 0:1, Rotterdam_binary = 0:1, Epistaxis_binary = 0:1)
if (!is.null(gose_column)) allowed_codes[[gose_column]] <- 1:8
if (!is.null(gcs_column)) allowed_codes[[gcs_column]] <- 3:15
if (!is.null(ct_column)) allowed_codes[[ct_column]] <- 0:1
for (variable in names(allowed_codes)) {
  values <- raw_data[[variable]]
  if (any(!is.na(values) & !values %in% allowed_codes[[variable]])) {
    stop('Unexpected code in ', variable, '. Check the source data.')
  }
  raw_data[[variable]] <- as.numeric(as.character(values))
}
age_numeric <- suppressWarnings(as.numeric(as.character(raw_data$Age)))
if (any(!is.na(raw_data$Age) & !is.finite(age_numeric)) ||
    any(age_numeric < 18, na.rm = TRUE)) stop('Check age coding and adult eligibility.')

# Retain the full eligible cohort for follow-up summaries.
data_all <- raw_data %>% mutate(
  ID = as.character(ID),
  Outcome = factor(FAV_DEV, levels = c(0, 1), labels = c('Favorable', 'Unfavorable')),
  Rotterdam = factor(Rotterdam_binary, levels = c(0, 1), labels = c('1-3', '4-6')),
  Severity = factor(GCS_Classes, levels = c(0, 1, 2), labels = c('Mild', 'Moderate', 'Severe')),
  Pupils = factor(Pupils_reactivity_binary, levels = c(0, 1), labels = c('Reactive', 'Unreactive')),
  Age = age_numeric,
  Epistaxis = factor(Epistaxis_binary, levels = c(0, 1), labels = c('No', 'Yes')),
  Followup = ifelse(is.na(FAV_DEV), 'Outcome unknown', 'Outcome observed')
)
for (variable in categorical_columns) {
  if (!variable %in% names(data_all)) stop('Unknown categorical column: ', variable)
  data_all[[variable]] <- factor(data_all[[variable]])
}
if (!is.null(centre_column)) data_all$Centre <- factor(raw_data[[centre_column]])
if (!is.null(gose_column)) {
  data_all$GOSE <- raw_data[[gose_column]]
  inconsistent <- !is.na(data_all$GOSE) &
    (is.na(data_all$FAV_DEV) | data_all$FAV_DEV != as.integer(data_all$GOSE <= 4))
  if (any(inconsistent)) stop('Reconcile GOSE and FAV_DEV for IDs: ',
                              paste(data_all$ID[inconsistent], collapse = ', '))
}
if (!is.null(gcs_column)) {
  raw_gcs <- raw_data[[gcs_column]]
  derived <- ifelse(raw_gcs <= 8, 2, ifelse(raw_gcs <= 12, 1, 0))
  if (any(derived != raw_data$GCS_Classes, na.rm = TRUE)) {
    stop('GCS_Classes conflicts with raw GCS. Severe TBI uses GCS <= 8.')
  }
}
if (!is.null(ct_column)) {
  data_all$CT <- raw_data[[ct_column]]
  if (any(data_all$CT == 0 & !is.na(data_all$Rotterdam), na.rm = TRUE)) {
    stop('Rotterdam is recorded for CT=0. Verify which scan CT refers to.')
  }
}
if (require_ct && is.null(ct_column)) stop('Map ct_column before using require_ct.')
ct_eligible <- rep(TRUE, nrow(data_all))
if (require_ct) ct_eligible <- !is.na(data_all$CT) & data_all$CT == 1
data <- data_all[!is.na(data_all$Outcome) & ct_eligible, ]
data1 <- data %>% select(ID, Outcome, Rotterdam, Severity, Pupils, Age, Epistaxis)
if (nlevels(droplevels(data1$Outcome)) != 2) stop('Both outcome groups are required.')
predictor_names <- c('Age', 'Severity', 'Pupils', 'Rotterdam', 'Epistaxis')
cat('\nOutcome distribution in analysis cohort:\n')
print(table(data1$Outcome))
# Verify an existing checkpoint before any previous output is overwritten.
run_signature <- list(version = 'simple_2026_11_20_v2', data = data1,
                      settings = list(m, maxit, inner_folds, B, B_inner, classification_threshold, tuning_measure, lambda_grid))
existing_checkpoint <- file.path(output_dir, 'bootstrap_checkpoint.rds')
if (file.exists(existing_checkpoint) &&
    !identical(readRDS(existing_checkpoint)$signature, run_signature)) {
  stop('Output directory contains a bootstrap checkpoint for different data/settings. Choose a new output_dir.')
}

# STEP 2: Cohort flow, missing data and descriptive tables
cohort_flow <- data.frame(
  Stage = c('Screened', 'Ineligible', 'Eligible input', 'Unknown outcome',
            'Known outcome excluded by CT requirement', 'Analysis', 'Unfavorable in analysis'),
  N = c(screened_n, ineligible_n, nrow(data_all), sum(is.na(data_all$Outcome)),
        sum(!is.na(data_all$Outcome) & !ct_eligible), nrow(data), sum(data$FAV_DEV)))
if (!is.na(screened_n) && !is.na(ineligible_n) &&
    screened_n - ineligible_n != nrow(data_all)) stop('Screening counts disagree with eligible input.')
save_csv(cohort_flow, 'cohort_flow.csv')
missing_summary <- data.frame(
  Variable = predictor_names,
  Missing_n = sapply(data1[predictor_names], function(x) sum(is.na(x))),
  Missing_percent = sapply(data1[predictor_names], function(x) mean(is.na(x)) * 100))
print(missing_summary)
save_csv(missing_summary, 'missing_data_summary.csv')

# One small function produces observed-data tables with explicit denominators.
# Continuous rows contain mean/SD and median/Q1/Q3. All percentages are within group.
observed_summary <- function(df, variables, group) {
  rows <- list()
  group <- as.character(group)
  group[is.na(group)] <- 'Unknown'
  for (g in unique(group)) {
    for (variable in variables) {
      x <- df[[variable]][group == g]
      n <- sum(!is.na(x))
      base <- data.frame(Group = g, Variable = variable, Total_n = length(x),
                         Observed_n = n, Missing_n = sum(is.na(x)))
      if (is.numeric(x)) {
        values <- rep(NA_real_, 5)
        if (n > 0) values <- c(mean(x, na.rm = TRUE), sd(x, na.rm = TRUE),
                               quantile(x, c(.25, .50, .75), na.rm = TRUE, names = FALSE))
        row <- cbind(base, Level = c('Mean', 'SD', 'Q1', 'Median', 'Q3'),
                     Value = values, Percent = NA_real_)
      } else {
        lev <- if (is.factor(x)) levels(x) else unique(x[!is.na(x)])
        if (!length(lev)) lev <- '(all missing)'
        counts <- sapply(lev, function(a) sum(x == a, na.rm = TRUE))
        row <- cbind(base, Level = lev, Value = as.numeric(counts),
                     Percent = if (n > 0) 100 * counts / n else NA_real_)
      }
      rows[[length(rows) + 1]] <- row
    }
  }
  bind_rows(rows)
}
table1_variables <- unique(c(predictor_names, extra_table1_columns))
save_csv(observed_summary(data, table1_variables, rep('All', nrow(data))), 'table1_overall.csv')
save_csv(observed_summary(data, table1_variables, data$Outcome), 'table1_by_outcome.csv')
followup_variables <- c(table1_variables, intersect('Centre', names(data_all)))
save_csv(observed_summary(data_all, followup_variables, data_all$Followup), 'followup_comparison.csv')
if (!is.null(stay_column)) {
  save_csv(observed_summary(data, stay_column, data$Outcome), 'hospital_course.csv')
}
if (!is.null(centre_column)) {
  centre_counts <- data_all %>% group_by(Centre) %>% summarise(
    Eligible = n(), Followed = sum(!is.na(Outcome)), Lost = sum(is.na(Outcome)),
    Events = sum(FAV_DEV == 1, na.rm = TRUE), .groups = 'drop')
  if (!is.null(gose_column)) {
    centre_counts <- left_join(centre_counts,
                               data_all %>% group_by(Centre) %>% summarise(
                                 Deaths = sum(GOSE == 1, na.rm = TRUE), GOSE_available = sum(!is.na(GOSE)), .groups = 'drop'),
                               by = 'Centre')
  }
  save_csv(centre_counts, 'centre_counts.csv')
}
if (!is.null(gose_column)) {
  gose_data <- data_all %>% mutate(GOSE = factor(GOSE, levels = 1:8))
  save_csv(observed_summary(gose_data, 'GOSE', rep('All eligible', nrow(gose_data))), 'GOSE_distribution.csv')
}
if (!is.null(ct_column)) {
  ct_data <- data_all %>% mutate(CT = factor(CT, levels = 0:1, labels = c('No CT', 'CT performed')))
  save_csv(observed_summary(ct_data, 'CT', ct_data$Severity), 'CT_coverage_by_GCS.csv')
}
if (!is.null(route_column)) {
  data_all[[route_column]] <- factor(data_all[[route_column]])
  save_csv(observed_summary(data_all, route_column, rep('All eligible', nrow(data_all))), 'inclusion_routes.csv')
}

# STEP 3: Observed-case univariable associations for table checking
# These estimates describe associations; they never select predictors.
crude_results <- list()
for (variable in table1_variables) {
  z <- data.frame(y = data$FAV_DEV, x = data[[variable]])
  z <- z[complete.cases(z), ]
  if (length(unique(z$x)) < 2 || length(unique(z$y)) < 2) next
  if (is.character(z$x)) z$x <- factor(z$x)
  if (is.factor(z$x)) z$x <- droplevels(z$x)
  fit_warnings <- character()
  fit <- withCallingHandlers(
    tryCatch(glm(y ~ x, data = z, family = binomial()), error = function(e) e),
    warning = function(w) {
      fit_warnings <<- c(fit_warnings, conditionMessage(w))
      invokeRestart('muffleWarning')
    })
  if (inherits(fit, 'error')) {
    crude_results[[variable]] <- data.frame(Variable = variable, Status = conditionMessage(fit))
    next
  }
  tab <- coef(summary(fit))[-1, , drop = FALSE]
  reference <- if (is.factor(z$x)) levels(z$x)[1] else 'Per one-unit increase'
  crude_results[[variable]] <- data.frame(
    Variable = variable, Term = rownames(tab), Reference = reference,
    N = nrow(z), Events = sum(z$y), OR = exp(tab[, 1]),
    Lower_95 = exp(tab[, 1] - 1.96 * tab[, 2]), Upper_95 = exp(tab[, 1] + 1.96 * tab[, 2]),
    P = tab[, 4], Status = if (fit$converged && !length(fit_warnings))
      'Observed-case Wald estimates' else paste('REVIEW convergence/separation', paste(fit_warnings, collapse = ' | ')))
}
save_csv(bind_rows(crude_results), 'crude_associations_observed.csv')

# STEP 4: Reusable imputation and fitting functions
# These functions ensure exactly the same operations in CV, bootstrap and final fit.

# Group duplicate IDs within bootstrap samples and stratify unique IDs by outcome.
make_folds <- function(df, k, seed) {
  patients <- df[!duplicated(df$ID), c('ID', 'Outcome')]
  k <- min(k, min(table(patients$Outcome)))
  if (k < 2) stop('Too few unique patients in one outcome group for CV.')
  set.seed(seed)
  fold_id <- integer(nrow(patients))
  for (level in levels(patients$Outcome)) {
    rows <- which(patients$Outcome == level)
    fold_id[rows] <- sample(rep(seq_len(k), length.out = length(rows)))
  }
  assignment <- fold_id[match(df$ID, patients$ID)]
  split(seq_len(nrow(df)), assignment)
}

# Inputs contain ONLY the predictors used by this model, never outcome or ID.
# Test observations cannot estimate imputation parameters (ignore=TRUE).
# Initialization and constant-variable handling use training data exclusively.
impute_predictors <- function(train, test = NULL, n_imp = m, iterations = maxit, seed = 2016) {
  training_only <- is.null(test)
  if (training_only) test <- train[FALSE, , drop = FALSE]
  if (!training_only && !anyNA(test)) return(replicate(n_imp, test, simplify = FALSE))
  variables <- names(train)
  if (ncol(train) == 1) {
    train$.constant <- 1
    test$.constant <- rep(1, nrow(test))
  }
  combined <- rbind(train, test)
  if (!anyNA(combined)) return(replicate(n_imp, combined[, variables, drop = FALSE], simplify = FALSE))
  meth <- rep('', ncol(combined)); names(meth) <- names(combined)
  pred <- matrix(1, ncol(combined), ncol(combined), dimnames = list(names(combined), names(combined)))
  diag(pred) <- 0
  initial <- combined
  set.seed(seed)
  for (variable in names(combined)) {
    donors <- train[[variable]][!is.na(train[[variable]])]
    if (!length(donors)) stop('No observed training values for ', variable)
    if (length(unique(donors)) == 1) pred[, variable] <- 0
    if (!anyNA(combined[[variable]])) next
    missing <- is.na(combined[[variable]])
    initial[[variable]][missing] <- donors[sample.int(length(donors), sum(missing), replace = TRUE)]
    if (length(unique(donors)) == 1) {
      meth[variable] <- 'sample'
      pred[variable, ] <- 0
    } else if (is.numeric(donors)) {
      meth[variable] <- 'pmm'
    } else {
      meth[variable] <- if (nlevels(donors) == 2) 'logreg' else 'polyreg'
    }
  }
  imputed_data <- mice(combined, m = n_imp, maxit = iterations,
                       method = meth, predictorMatrix = pred, data.init = initial,
                       ignore = c(rep(FALSE, nrow(train)), rep(TRUE, nrow(test))),
                       remove.constant = FALSE, remove.collinear = FALSE,
                       seed = seed, printFlag = FALSE)
  result <- lapply(seq_len(n_imp), function(j) {
    completed <- complete(imputed_data, j)
    rows <- if (training_only) seq_len(nrow(train)) else nrow(train) + seq_len(nrow(test))
    completed[rows, variables, drop = FALSE]
  })
  if (any(sapply(result, anyNA))) stop('Imputation left missing values. Inspect diagnostics.')
  attr(result, 'mids') <- imputed_data
  result
}

# Explicit coding preserves reference groups in resamples lacking a category.
make_x <- function(df) {
  columns <- list()
  for (variable in names(df)) {
    x <- df[[variable]]
    if (is.factor(x)) {
      for (level in levels(x)[-1]) columns[[paste(variable, level, sep = '_')]] <- as.numeric(x == level)
    } else columns[[variable]] <- x
  }
  X <- do.call(cbind, columns)
  storage.mode(X) <- 'double'
  X
}

# Coefficients are on the original predictor scales; zero coefficients are retained.
coefficient_path <- function(completed_data, y) {
  coefficients <- vector('list', length(completed_data))
  for (j in seq_along(completed_data)) {
    X <- make_x(completed_data[[j]])
    if (all(apply(X, 2, function(x) length(unique(x)) == 1))) {
      beta <- matrix(0, ncol(X) + 1, length(lambda_grid),
                     dimnames = list(c('(Intercept)', colnames(X)), NULL))
      beta[1, ] <- qlogis(mean(y))
    } else {
      fit <- glmnet(X, y, family = 'binomial', alpha = 1,
                    lambda = lambda_grid, standardize = TRUE)
      beta <- as.matrix(coef(fit, s = lambda_grid))
    }
    coefficients[[j]] <- beta
  }
  Reduce('+', coefficients) / length(coefficients)
}

predict_lasso <- function(model, newdata, seed = 2016) {
  completed <- impute_predictors(model$training_predictors, newdata[, model$variables, drop = FALSE],
                                 n_imp = model$m, iterations = model$maxit, seed = seed)
  risks <- lapply(completed, function(z) plogis(cbind(1, make_x(z)) %*% model$coefficients))
  as.numeric(Reduce('+', risks) / length(risks))
}

fit_lasso <- function(train, variables, seed = 2016) {
  y <- as.integer(train$Outcome == 'Unfavorable')
  folds <- make_folds(train, inner_folds, seed)
  inner_predictions <- matrix(NA_real_, nrow(train), length(lambda_grid))
  for (j in seq_along(folds)) {
    validation_rows <- folds[[j]]
    development_rows <- setdiff(seq_len(nrow(train)), validation_rows)
    development <- train[development_rows, variables, drop = FALSE]
    validation <- train[validation_rows, variables, drop = FALSE]
    imputed_training <- impute_predictors(development, seed = seed + j)
    beta <- coefficient_path(imputed_training, y[development_rows])
    imputed_validation <- impute_predictors(development, validation, seed = seed + 100 + j)
    probabilities <- lapply(imputed_validation, function(z) plogis(cbind(1, make_x(z)) %*% beta))
    inner_predictions[validation_rows, ] <- Reduce('+', probabilities) / m
  }
  if (tuning_measure == 'auc') {
    # Average within-fold AUCs, matching the purpose of original AUC tuning.
    scores <- sapply(seq_along(lambda_grid), function(k) mean(sapply(folds, function(rows) {
      as.numeric(auc(roc(y[rows], inner_predictions[rows, k], levels = c(0, 1), direction = '<', quiet = TRUE)))
    })))
    best <- which.max(scores)
  } else if (tuning_measure == 'deviance') {
    scores <- apply(inner_predictions, 2, function(p) {
      p <- pmin(pmax(p, 1e-8), 1 - 1e-8)
      -2 * mean(y * log(p) + (1 - y) * log1p(-p))
    })
    best <- which.min(scores)
  } else stop('tuning_measure must be auc or deviance.')
  imputed_training <- impute_predictors(train[, variables, drop = FALSE], seed = seed + 1000)
  beta <- coefficient_path(imputed_training, y)
  list(coefficients = beta[, best], lambda = lambda_grid[best],
       tuning = data.frame(Lambda = lambda_grid, Criterion = scores, Selected = seq_along(scores) == best),
       boundary = best %in% c(1, length(lambda_grid)),
       variables = variables, training_predictors = train[, variables, drop = FALSE],
       m = m, maxit = maxit, imputation_diagnostics = attr(imputed_training, 'mids'))
}

# STEP 5: Performance calculations
safe_div <- function(num, den) if (den > 0) num / den else NA_real_
calc_binary_metrics <- function(y_true, prob, threshold = classification_threshold) {
  stopifnot(length(y_true) == length(prob), all(is.finite(prob)), all(prob >= 0 & prob <= 1))
  pred_class <- prob >= threshold
  TP <- sum(pred_class & y_true == 1); TN <- sum(!pred_class & y_true == 0)
  FP <- sum(pred_class & y_true == 0); FN <- sum(!pred_class & y_true == 1)
  brier <- mean((y_true - prob)^2)
  brier_null <- mean((y_true - mean(y_true))^2)
  AUC <- intercept <- slope <- NA_real_
  if (length(unique(y_true)) == 2) {
    AUC <- as.numeric(auc(roc(y_true, prob, levels = c(0, 1), direction = '<', quiet = TRUE)))
    logit_pred <- qlogis(pmin(pmax(prob, 1e-6), 1 - 1e-6))
    cal0 <- suppressWarnings(glm(y_true ~ 1 + offset(logit_pred), family = binomial()))
    if (cal0$converged && !cal0$boundary) intercept <- unname(coef(cal0)[1])
    if (sd(logit_pred) > 1e-8) {
      cal1 <- suppressWarnings(glm(y_true ~ logit_pred, family = binomial()))
      if (cal1$converged && !cal1$boundary) slope <- unname(coef(cal1)[2])
    }
  }
  c(AUC = AUC, Brier = brier, BrierSkill = 1 - safe_div(brier, brier_null),
    Calibration_intercept = intercept, Calibration_slope = slope,
    Sensitivity = safe_div(TP, TP + FN), Specificity = safe_div(TN, TN + FP),
    PPV = safe_div(TP, TP + FP), NPV = safe_div(TN, TN + FN), Accuracy = (TP + TN) / length(y_true),
    Observed_risk = mean(y_true), Mean_predicted_risk = mean(prob), Classified_risk = mean(pred_class))
}

# STEP 6: Unweighted stratified nested LASSO cross-validation
model_predictors <- list(
  Full = predictor_names,
  GCS_only = 'Severity',
  Without_epistaxis = c('Age', 'Severity', 'Pupils', 'Rotterdam'))
folds <- make_folds(data1, outer_folds, 123)
all_cv_predictions <- list()
all_fold_metrics <- list()
all_lambda <- list()
for (i in seq_along(folds)) {
  cat('\nOuter fold', i, 'of', length(folds), '\n')
  test_idx <- folds[[i]]
  train_idx <- setdiff(seq_len(nrow(data1)), test_idx)
  for (model_name in names(model_predictors)) {
    fit <- fit_lasso(data1[train_idx, ], model_predictors[[model_name]], seed = 1000 + i)
    prob_test <- predict_lasso(fit, data1[test_idx, ], seed = 2000 + i)
    y_test <- as.integer(data1$Outcome[test_idx] == 'Unfavorable')
    all_cv_predictions[[length(all_cv_predictions) + 1]] <- data.frame(
      ID = data1$ID[test_idx], Model = model_name, Fold = i, y_test = y_test, prob_test = prob_test)
    all_fold_metrics[[length(all_fold_metrics) + 1]] <- data.frame(
      Model = model_name, Fold = i, N = length(test_idx), Events = sum(y_test),
      Non_events = sum(y_test == 0), t(calc_binary_metrics(y_test, prob_test)))
    all_lambda[[length(all_lambda) + 1]] <- data.frame(
      Model = model_name, Fold = i, Lambda = fit$lambda, Grid_boundary = fit$boundary)
  }
}
cv_predictions <- bind_rows(all_cv_predictions)
final_results_per_fold <- bind_rows(all_fold_metrics)
save_csv(cv_predictions, 'cross_validated_predictions.csv')
save_csv(final_results_per_fold, 'performance_per_fold.csv')
save_csv(bind_rows(all_lambda), 'lambda_per_fold.csv')
performance_by_model <- cv_predictions %>% group_by(Model) %>%
  group_modify(~as.data.frame(t(calc_binary_metrics(.x$y_test, .x$prob_test)))) %>% ungroup()
print(performance_by_model)
save_csv(performance_by_model, 'cross_validated_performance_point_estimates.csv')

# STEP 7: Final penalized models and manuscript Table 2
final_models <- list()
apparent_results <- list()
coefficient_tables <- list()
y <- as.integer(data1$Outcome == 'Unfavorable')
for (model_name in names(model_predictors)) {
  final_models[[model_name]] <- fit_lasso(data1, model_predictors[[model_name]], seed = 3000)
  fit <- final_models[[model_name]]
  probability <- predict_lasso(fit, data1, seed = 4000)
  apparent_results[[model_name]] <- calc_binary_metrics(y, probability)
  coefficient_tables[[model_name]] <- data.frame(
    Model = model_name, Term = names(fit$coefficients), Penalized_coefficient = as.numeric(fit$coefficients),
    Exp_coefficient = exp(fit$coefficients), Lambda = fit$lambda)
  save_csv(fit$tuning, paste0('lambda_selection_', model_name, '.csv'))
  if (!is.null(fit$imputation_diagnostics)) {
    saveRDS(fit$imputation_diagnostics, file.path(output_dir, paste0('imputation_diagnostics_', model_name, '.rds')))
    if (!is.null(fit$imputation_diagnostics$loggedEvents)) {
      save_csv(fit$imputation_diagnostics$loggedEvents, paste0('imputation_events_', model_name, '.csv'))
    }
  }
}
save_csv(bind_rows(coefficient_tables), 'table2_penalized_coefficients.csv')
saveRDS(final_models, file.path(output_dir, 'final_models.rds'))
beta <- final_models$Full$coefficients
linear_predictor <- paste(sprintf('%+.10g * %s', beta[-1], names(beta)[-1]), collapse = ' ')
writeLines(c(paste('LP =', sprintf('%.10g', beta[1]), linear_predictor),
             'P(unfavorable at 3 months) = 1 / (1 + exp(-LP))',
             'Categorical terms are 0/1 indicators. Reference groups are Mild, Reactive, 1-3, No.',
             'Age is in years. Use the unrounded saved coefficients for calculations.',
             'This equation uses averaged penalized coefficients and requires complete inputs.',
             'For missing inputs use predict_lasso(), which averages risks over predictor imputations.',
             'No conventional coefficient p-values or Rubin-pooled coefficient CIs are claimed.',
             'Saved models and diagnostic files include patient-level predictors; handle them accordingly.'),
           file.path(output_dir, 'final_prediction_equation.txt'))

# STEP 8: Bootstrap optimism correction and two-stage 95% CIs
# Two-stage intervals: percentiles of separately optimism-corrected estimates.
# This avoids treating dependent folds or imputed copies as independent patients.
# Keep IDs unchanged when sampling with replacement: inner CV groups duplicates.
# B>=200 and B_inner>=200 are required here before generating intervals.
# More replicates improve Monte Carlo precision; small-sample uncertainty remains.
bootstrap_apparent <- bootstrap_test <- vector('list', B)
bootstrap_error <- rep(NA_character_, B)
bootstrap_boundary <- integer(B)
checkpoint_file <- file.path(output_dir, 'bootstrap_checkpoint.rds')
if (file.exists(checkpoint_file)) {
  checkpoint <- readRDS(checkpoint_file)
  if (!identical(checkpoint$signature, run_signature)) {
    stop('Existing bootstrap checkpoint uses different data/settings. Use a new output_dir.')
  }
  bootstrap_apparent <- checkpoint$apparent
  bootstrap_test <- checkpoint$test
  bootstrap_error <- checkpoint$error
  bootstrap_boundary <- checkpoint$boundary
}
for (b in seq_len(B)) {
  if (!is.null(bootstrap_apparent[[b]])) next
  cat('Bootstrap', b, 'of', B, '\n')
  set.seed(10000 + b)
  boot_idx <- sample.int(nrow(data1), nrow(data1), replace = TRUE)
  boot_data <- data1[boot_idx, ]
  result <- tryCatch({
    apparent_b <- test_b <- list()
    boundary_b <- 0L
    for (model_name in names(model_predictors)) {
      fit_b <- fit_lasso(boot_data, model_predictors[[model_name]], seed = 20000 + b)
      boundary_b <- boundary_b + fit_b$boundary
      apparent_b[[model_name]] <- calc_binary_metrics(
        as.integer(boot_data$Outcome == 'Unfavorable'), predict_lasso(fit_b, boot_data, seed = 30000 + b))
      test_b[[model_name]] <- calc_binary_metrics(y, predict_lasso(fit_b, data1, seed = 40000 + b))
    }
    list(apparent = apparent_b, test = test_b, boundary = boundary_b)
  }, error = function(e) e)
  if (inherits(result, 'error')) {
    bootstrap_error[b] <- conditionMessage(result)
    bootstrap_apparent[[b]] <- NA_real_  # Record failed attempts; never hide them.
    bootstrap_test[[b]] <- NA_real_
  } else {
    bootstrap_apparent[[b]] <- result$apparent
    bootstrap_test[[b]] <- result$test
    bootstrap_boundary[b] <- result$boundary
  }
  temporary_file <- paste0(checkpoint_file, '.tmp')
  saveRDS(list(signature = run_signature, apparent = bootstrap_apparent,
               test = bootstrap_test, error = bootstrap_error, boundary = bootstrap_boundary), temporary_file)
  if (file.exists(checkpoint_file)) {
    file.copy(checkpoint_file, paste0(checkpoint_file, '.previous'), overwrite = TRUE)
  }
  if (!file.copy(temporary_file, checkpoint_file, overwrite = TRUE)) stop('Could not save bootstrap checkpoint.')
  unlink(temporary_file)
}
save_csv(data.frame(Replicate = seq_len(B), Error = bootstrap_error, Grid_boundary_models = bootstrap_boundary),
         'bootstrap_status.csv')
valid_bootstrap <- which(is.na(bootstrap_error) & sapply(bootstrap_apparent, is.list))
if (!length(valid_bootstrap)) stop('No successful bootstrap replicates. Inspect bootstrap_status.csv.')

# Paired differences use the same patients and resamples for both models.
apparent_results$Full_minus_GCS <- apparent_results$Full - apparent_results$GCS_only
for (b in valid_bootstrap) {
  bootstrap_apparent[[b]]$Full_minus_GCS <- bootstrap_apparent[[b]]$Full - bootstrap_apparent[[b]]$GCS_only
  bootstrap_test[[b]]$Full_minus_GCS <- bootstrap_test[[b]]$Full - bootstrap_test[[b]]$GCS_only
}

# Second stage: estimate optimism WITHIN each first-stage bootstrap sample.
# Save every ten attempts (and the last one). On interruption at most nine are rerun.
# Do not replace this stage with percentiles of apparent calibration: the apparent
# calibration intercept can be approximately zero by construction.
bootstrap_corrected <- vector('list', B)
second_stage_status <- list()
for (b in valid_bootstrap) {
  set.seed(10000 + b)
  boot_data <- data1[sample.int(nrow(data1), nrow(data1), replace = TRUE), ]
  boot_y <- as.integer(boot_data$Outcome == 'Unfavorable')
  stage2_file <- file.path(output_dir, sprintf('bootstrap_stage2_%04d.rds', b))
  stage2 <- list(signature = run_signature, optimism = vector('list', B_inner),
                 error = rep(NA_character_, B_inner), boundary = integer(B_inner))
  if (file.exists(stage2_file)) {
    stage2 <- readRDS(stage2_file)
    if (!identical(stage2$signature, run_signature)) stop('Second-stage checkpoint settings differ.')
  }
  for (s in seq_len(B_inner)) {
    if (!is.null(stage2$optimism[[s]])) next
    seed_s <- 100000 + (b - 1) * B_inner + s
    set.seed(seed_s)
    inner_data <- boot_data[sample.int(nrow(boot_data), nrow(boot_data), replace = TRUE), ]
    result <- tryCatch({
      inner_apparent <- inner_test <- list()
      boundary_s <- 0L
      for (model_name in names(model_predictors)) {
        fit_s <- fit_lasso(inner_data, model_predictors[[model_name]], seed = seed_s + 1000000)
        boundary_s <- boundary_s + fit_s$boundary
        inner_apparent[[model_name]] <- calc_binary_metrics(
          as.integer(inner_data$Outcome == 'Unfavorable'),
          predict_lasso(fit_s, inner_data, seed = seed_s + 2000000))
        inner_test[[model_name]] <- calc_binary_metrics(boot_y,
                                                        predict_lasso(fit_s, boot_data, seed = seed_s + 3000000))
      }
      inner_apparent$Full_minus_GCS <- inner_apparent$Full - inner_apparent$GCS_only
      inner_test$Full_minus_GCS <- inner_test$Full - inner_test$GCS_only
      list(optimism = Map('-', inner_apparent, inner_test), boundary = boundary_s)
    }, error = function(e) e)
    if (inherits(result, 'error')) {
      stage2$error[s] <- conditionMessage(result)
      stage2$optimism[[s]] <- NA_real_ # Keep failed attempts in the denominator.
    } else {
      stage2$optimism[[s]] <- result$optimism
      stage2$boundary[s] <- result$boundary
    }
    if (s %% 10 == 0 || s == B_inner) {
      cat('Second-stage bootstrap:', b, 'of', B, '; inner', s, 'of', B_inner, '\n')
      saveRDS(stage2, paste0(stage2_file, '.tmp'))
      if (file.exists(stage2_file)) file.copy(stage2_file, paste0(stage2_file, '.previous'), overwrite = TRUE)
      if (!file.copy(paste0(stage2_file, '.tmp'), stage2_file, overwrite = TRUE)) stop('Could not save second-stage checkpoint.')
      unlink(paste0(stage2_file, '.tmp'))
    }
  }
  second_stage_status[[b]] <- data.frame(Replicate = b, Inner_replicate = seq_len(B_inner),
                                         Error = stage2$error, Grid_boundary_models = stage2$boundary)
  valid_s <- which(sapply(stage2$optimism, is.list))
  bootstrap_corrected[[b]] <- lapply(names(apparent_results), function(model_name) {
    original <- bootstrap_apparent[[b]][[model_name]]
    correction <- sapply(names(original), function(metric) {
      values <- vapply(valid_s, function(s) unname(stage2$optimism[[s]][[model_name]][metric]), numeric(1))
      if (sum(is.finite(values)) >= ceiling(.95 * B_inner)) mean(values[is.finite(values)]) else NA_real_
    })
    original - correction
  })
  names(bootstrap_corrected[[b]]) <- names(apparent_results)
}
save_csv(bind_rows(second_stage_status), 'bootstrap_second_stage_status.csv')
saveRDS(bootstrap_corrected, file.path(output_dir, 'bootstrap_corrected_estimates.rds'))

# Assemble Table 3. Point estimates use first-stage mean optimism; interval
# limits are percentiles of second-stage-corrected estimates (Noma Algorithm 2).
# The 95% success rule is a reporting safeguard, not a guarantee of CI coverage.
# Intervals are not clipped to 0/1: implausible values flag instability.
table3_rows <- list()
for (model_name in names(apparent_results)) {
  metrics <- setdiff(names(apparent_results[[model_name]]),
                     c('Observed_risk', 'Mean_predicted_risk', 'Classified_risk'))
  if (model_name == 'Full_minus_GCS') metrics <- c('AUC', 'Brier')
  for (metric in metrics) {
    values_apparent <- sapply(valid_bootstrap, function(b) bootstrap_apparent[[b]][[model_name]][metric])
    values_test <- sapply(valid_bootstrap, function(b) bootstrap_test[[b]][[model_name]][metric])
    values_corrected <- sapply(valid_bootstrap, function(b) bootstrap_corrected[[b]][[model_name]][metric])
    ok <- is.finite(values_apparent) & is.finite(values_test)
    optimism <- if (sum(ok) >= ceiling(.95 * B)) mean(values_apparent[ok] - values_test[ok]) else NA_real_
    estimate <- apparent_results[[model_name]][metric] - optimism
    valid_ci <- is.finite(values_corrected)
    enough <- B >= 200 && B_inner >= 200 && sum(valid_ci) >= ceiling(.95 * B) && is.finite(estimate)
    limits <- if (enough) quantile(values_corrected[valid_ci], c(.025, .975), names = FALSE) else c(NA_real_, NA_real_)
    table3_rows[[length(table3_rows) + 1]] <- data.frame(
      Model = model_name, Metric = metric, Apparent = apparent_results[[model_name]][metric],
      Mean_optimism = optimism, Optimism_corrected = estimate,
      Lower_95 = limits[1], Upper_95 = limits[2], Valid_bootstraps = sum(ok),
      Valid_CI_bootstraps = sum(valid_ci), Requested = B, Inner_requested = B_inner,
      CI_method = 'Two-stage percentile bootstrap',
      Status = if (enough) 'Calculated' else 'Insufficient replicates or nonestimable metric')
  }
}
table3 <- bind_rows(table3_rows)
save_csv(table3, 'table3_bootstrap_validated_performance.csv')
save_csv(filter(table3, Model == 'Full_minus_GCS'), 'added_value_over_GCS.csv')
print(filter(table3, Model == 'Full'))

# STEP 9: Threshold results and observed/predicted percentages
threshold_table <- cv_predictions %>% group_by(Model) %>% summarise(
  Threshold = classification_threshold, N = n(), Events = sum(y_test),
  TP = sum(y_test == 1 & prob_test >= classification_threshold),
  TN = sum(y_test == 0 & prob_test < classification_threshold),
  FP = sum(y_test == 0 & prob_test >= classification_threshold),
  FN = sum(y_test == 1 & prob_test < classification_threshold),
  Observed_percent = 100 * mean(y_test), Mean_predicted_percent = 100 * mean(prob_test),
  Classified_percent = 100 * mean(prob_test >= classification_threshold), .groups = 'drop')
save_csv(threshold_table, 'threshold_counts_and_percentages.csv')

# STEP 10: Calibration and ROC plots using one OOF risk per patient
# Figures describe the nested-CV predictions; Table 3 contains bootstrap estimates.
full_predictions <- filter(cv_predictions, Model == 'Full')
breaks <- unique(quantile(full_predictions$prob_test, seq(0, 1, .2), names = FALSE))
full_predictions$risk_group <- if (length(breaks) > 1) {
  cut(full_predictions$prob_test, breaks, include.lowest = TRUE)
} else factor(rep('All', nrow(full_predictions)))
calibration_plot_data <- full_predictions %>% group_by(risk_group) %>% summarise(
  mean_predicted_probability = mean(prob_test), observed_event_rate = mean(y_test),
  Events = sum(y_test), N = n(), .groups = 'drop')
calibration_limits <- t(mapply(function(e, n) binom.test(e, n)$conf.int,
                               calibration_plot_data$Events, calibration_plot_data$N))
calibration_plot_data$Lower <- calibration_limits[, 1]
calibration_plot_data$Upper <- calibration_limits[, 2]
save_csv(calibration_plot_data, 'calibration_plot_data.csv')
calibration_plot <- ggplot(calibration_plot_data,
                           aes(mean_predicted_probability, observed_event_rate)) +
  geom_abline(intercept = 0, slope = 1, linetype = 'dashed') +
  geom_errorbar(aes(ymin = Lower, ymax = Upper), width = .01) +
  geom_point(aes(size = N)) + coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(x = 'Mean out-of-fold predicted risk', y = 'Observed event rate',
       caption = 'Bars are binomial intervals conditional on risk groups; they exclude model-development uncertainty.') +
  theme_minimal()
ggsave(file.path(output_dir, 'calibration_plot_cross_validated.png'), calibration_plot, width = 7, height = 5, dpi = 300)
roc_data <- list()
for (model_name in names(model_predictors)) {
  z <- filter(cv_predictions, Model == model_name)
  roc_cv <- roc(z$y_test, z$prob_test, levels = c(0, 1), direction = '<', quiet = TRUE)
  roc_data[[model_name]] <- data.frame(Model = model_name,
                                       False_positive_rate = 1 - roc_cv$specificities, Sensitivity = roc_cv$sensitivities)
}
roc_plot <- ggplot(bind_rows(roc_data), aes(False_positive_rate, Sensitivity, colour = Model)) +
  geom_path() + geom_abline(intercept = 0, slope = 1, linetype = 'dashed') +
  coord_equal() + labs(x = '1 - Specificity', y = 'Sensitivity') + theme_minimal()
ggsave(file.path(output_dir, 'roc_plot_cross_validated.png'), roc_plot, width = 7, height = 5, dpi = 300)

# Optional exploratory net benefit. Only supply clinically justified thresholds.
if (length(decision_thresholds)) {
  if (any(decision_thresholds <= 0 | decision_thresholds >= 1)) stop('Decision thresholds must be between 0 and 1.')
  decision_curve <- list()
  for (threshold in decision_thresholds) {
    decision_curve[[length(decision_curve) + 1]] <- cv_predictions %>% group_by(Model) %>% summarise(
      Threshold = threshold,
      Net_benefit = mean(y_test == 1 & prob_test >= threshold) -
        mean(y_test == 0 & prob_test >= threshold) * threshold / (1 - threshold),
      Treat_all = mean(y_test) - (1 - mean(y_test)) * threshold / (1 - threshold),
      Treat_none = 0, .groups = 'drop')
  }
  save_csv(bind_rows(decision_curve), 'exploratory_decision_curve.csv')
}

# STEP 11: Performance by severity and centre sensitivity analysis
subgroup_predictions <- left_join(full_predictions, data %>% select(ID, Severity), by = 'ID')
severity_performance <- subgroup_predictions %>% group_by(Severity) %>%
  group_modify(~data.frame(N = nrow(.x), Events = sum(.x$y_test),
                           t(calc_binary_metrics(.x$y_test, .x$prob_test)))) %>% ungroup()
save_csv(severity_performance, 'performance_by_GCS_point_estimates.csv')
# Sparse subgroup calibration slopes are exploratory; NA indicates nonestimability.
if (!is.null(centre_column) && !anyNA(data$Centre) && nlevels(droplevels(data$Centre)) >= 3) {
  centres <- unique(as.character(data$Centre))
  centre_predictions <- list(); centre_status <- list()
  for (i in seq_along(centres)) {
    test_idx <- which(as.character(data$Centre) == centres[i])
    train_idx <- setdiff(seq_len(nrow(data1)), test_idx)
    result <- tryCatch({
      rows <- list()
      for (model_name in names(model_predictors)) {
        fit <- fit_lasso(data1[train_idx, ], model_predictors[[model_name]], seed = 50000 + i)
        rows[[model_name]] <- data.frame(Centre = centres[i], Model = model_name,
                                         ID = data1$ID[test_idx], y_test = y[test_idx],
                                         prob_test = predict_lasso(fit, data1[test_idx, ], seed = 60000 + i))
      }
      bind_rows(rows)
    }, error = function(e) e)
    if (inherits(result, 'error')) {
      centre_status[[i]] <- data.frame(Centre = centres[i], Status = conditionMessage(result))
    } else {
      centre_predictions[[i]] <- result
      centre_status[[i]] <- data.frame(Centre = centres[i], Status = 'Completed')
    }
  }
  save_csv(bind_rows(centre_status), 'centre_validation_status.csv')
  if (length(centre_predictions)) {
    centre_predictions <- bind_rows(centre_predictions)
    save_csv(centre_predictions, 'internal_external_predictions.csv')
    centre_performance <- centre_predictions %>% group_by(Centre, Model) %>%
      group_modify(~data.frame(N = nrow(.x), Events = sum(.x$y_test),
                               t(calc_binary_metrics(.x$y_test, .x$prob_test)))) %>% ungroup()
    save_csv(centre_performance, 'internal_external_performance_point_estimates.csv')
  }
} else {
  message('Centre validation unavailable: map complete centre data for at least three hospitals.')
}

# STEP 12: Loss-to-follow-up sensitivity analyses
events <- sum(data_all$FAV_DEV, na.rm = TRUE)
lost <- sum(is.na(data_all$Outcome))
known <- sum(!is.na(data_all$Outcome))
followup_bounds <- data.frame(
  Scenario = c('Observed outcomes', 'All unknown favorable', 'All unknown unfavorable'),
  Events = c(events, events, events + lost), N = c(known, nrow(data_all), nrow(data_all)),
  Risk = c(events / known, events / nrow(data_all), (events + lost) / nrow(data_all)))
save_csv(followup_bounds, 'followup_event_rate_bounds.csv')
if (!lost) message('No unknown outcomes in input. Loss-to-follow-up comparisons require records with unknown outcomes.')

# Optional exploratory IPW analysis. This assumes measured baseline information
# adequately explains follow-up, and requires adequate observation probabilities.
# Fixed ridge penalty 0.01 stabilizes the FOLLOW-UP model; report this choice.
# No CIs or weighted AUC are claimed for this supplementary sensitivity analysis.
if (run_followup_weighting && lost > 0) {
  followed <- as.integer(!is.na(data_all$Outcome))
  completed <- impute_predictors(data_all[predictor_names], seed = 70000)
  followup_probability <- matrix(NA_real_, nrow(data_all), m)
  for (j in seq_len(m)) {
    X <- make_x(completed[[j]])
    if (!is.null(centre_column) && !anyNA(data_all$Centre) && nlevels(droplevels(data_all$Centre)) > 1) {
      X <- cbind(X, model.matrix(~ Centre, data = data_all)[, -1, drop = FALSE])
    }
    followup_fit <- glmnet(X, followed, family = 'binomial', alpha = 0, lambda = .01)
    followup_probability[, j] <- as.numeric(predict(followup_fit, X, s = .01, type = 'response'))
  }
  observation_probability <- rowMeans(followup_probability)
  z <- full_predictions
  weights <- 1 / observation_probability[match(z$ID, data_all$ID)]
  if (any(!is.finite(weights))) stop('Invalid follow-up weights.')
  lp <- qlogis(pmin(pmax(z$prob_test, 1e-6), 1 - 1e-6))
  cal0 <- suppressWarnings(glm(z$y_test ~ 1 + offset(lp), family = binomial(), weights = weights))
  cal1 <- suppressWarnings(glm(z$y_test ~ lp, family = binomial(), weights = weights))
  save_csv(data.frame(ID = z$ID, Followup_weight = weights), 'followup_weights.csv')
  save_csv(data.frame(Effective_N = sum(weights)^2 / sum(weights^2), Maximum_weight = max(weights),
                      Weighted_observed_risk = weighted.mean(z$y_test, weights),
                      Weighted_predicted_risk = weighted.mean(z$prob_test, weights),
                      Weighted_Brier = weighted.mean((z$y_test - z$prob_test)^2, weights),
                      Calibration_intercept = if (cal0$converged) unname(coef(cal0)[1]) else NA_real_,
                      Calibration_slope = if (cal1$converged) unname(coef(cal1)[2]) else NA_real_),
           'followup_weighted_sensitivity_point_estimates.csv')
}

# STEP 13: Optional sample-size adequacy and reproducibility
if (!is.na(anticipated_cs_R2)) {
  if (!requireNamespace('pmsampsize', quietly = TRUE)) stop('Install pmsampsize for the requested assessment.')
  size_assessment <- pmsampsize::pmsampsize(type = 'b', csrsquared = anticipated_cs_R2,
                                            parameters = candidate_parameters, prevalence = mean(y))
  writeLines(capture.output(size_assessment), file.path(output_dir, 'retrospective_sample_size_assessment.txt'))
}
writeLines(capture.output(sessionInfo()), file.path(output_dir, 'sessionInfo.txt'))
saveRDS(list(m = m, maxit = maxit, B = B, B_inner = B_inner, outer_folds = outer_folds, inner_folds = inner_folds,
             threshold = classification_threshold, tuning_measure = tuning_measure, lambda_grid = lambda_grid,
             candidate_parameters = candidate_parameters, require_ct = require_ct), file.path(output_dir, 'analysis_settings.rds'))
if (!is.null(final_models$Full$imputation_diagnostics)) {
  pdf(file.path(output_dir, 'imputation_trace_plots.pdf'))
  print(plot(final_models$Full$imputation_diagnostics))
  dev.off()
}