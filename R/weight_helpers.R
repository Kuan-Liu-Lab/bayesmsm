# Stop assignment and censoring models after a first event or loss to follow-up.
# The current interval remains eligible: L -> A -> C -> Y within an interval.
weight_risk_data <- function(data, treatment, event = NULL, censor = NULL) {
  data <- as.data.frame(data)
  visits <- length(treatment)
  if (!nrow(data) || !visits || anyDuplicated(treatment) ||
      !all(treatment %in% names(data))) {
    stop("Treatment models must name distinct treatment columns in non-empty data.")
  }
  if (!is.null(event) && (!is.character(event) || length(event) != visits ||
      anyNA(event) || anyDuplicated(event) || !all(event %in% names(data)) ||
      any(event %in% c(treatment, censor)))) {
    stop("event must name one distinct event column per treatment visit in data.")
  }
  if (!all(censor[!is.na(censor)] %in% names(data))) {
    stop("Censoring models must name censoring columns in data.")
  }
  indicators <- c(event, censor[!is.na(censor)])
  for (column in indicators) {
    values <- data[[column]]
    if (!(is.numeric(values) || is.logical(values)) ||
        any(!is.na(values) & !values %in% c(0, 1))) {
      stop("Event and censoring indicators must be 0, 1, or NA.")
    }
  }
  followed <- rep(TRUE, nrow(data))
  for (v in seq_len(visits)) {
    data[[treatment[v]]][!followed] <- NA
    if (!is.null(event)) {
      outcome <- data[[event[v]]]
      followed <- followed & !is.na(outcome) & outcome == 0
    }
    if (!is.null(censor) && !is.na(censor[v])) {
      censored <- data[[censor[v]]]
      followed <- followed & !is.na(censored) & censored == 0
    }
  }
  observed <- !is.na(as.matrix(data[, treatment, drop = FALSE]))
  if (any(!observed[, 1]) || (visits > 1 &&
      any(observed[, -1, drop = FALSE] & !observed[, -visits, drop = FALSE]))) {
    stop("Treatment follow-up must be monotone and start at visit 1.")
  }
  if (any(colSums(observed) == 0)) {
    stop("Each treatment visit must have at least one observed unit in its risk set.")
  }
  for (v in seq_len(visits)) {
    values <- data[[treatment[v]]][observed[, v]]
    if (!(is.numeric(values) || is.logical(values)) || any(!values %in% c(0, 1))) {
      stop("Treatment indicators in the risk set must be 0 or 1.")
    }
  }
  colnames(observed) <- paste0("visit", seq_len(visits))
  list(data = data, risk_set = observed)
}

# Use the first visit requiring each variable to determine its vector length.
# Later models index the same sorted people, never independently dropped NAs.
weight_jags_variables <- function(data, model_variables, observed) {
  data <- data[order(rowSums(observed), decreasing = TRUE), , drop = FALSE]
  result <- list()
  for (v in seq_along(model_variables)) {
    for (column in model_variables[[v]]) {
      if (is.null(result[[column]])) {
        result[[column]] <- data[[column]][seq_len(sum(observed[, v]))]
      }
    }
  }
  result
}

# Ratio of posterior-predictive cumulative probabilities, not mean draw ratios.
# Accumulation and posterior averaging in log space also avoid underflow.
posterior_predictive_weights <- function(posterior, data, treatment_models,
                                         marginal_models, censor_models = list()) {
  draws <- nrow(posterior)
  units <- nrow(data)
  visits <- length(treatment_models)
  log_numerator <- log_denominator <- matrix(0, draws, units)
  weights <- matrix(NA_real_, units, visits)
  linear_predictor <- function(predictors, coefficients) {
    design <- cbind(1, as.matrix(data[, predictors, drop = FALSE]))
    tcrossprod(posterior[, coefficients, drop = FALSE], design)
  }
  log_mean <- function(values) {
    maximum <- apply(values, 2, max)
    answer <- maximum + log(colMeans(exp(sweep(values, 2, maximum, "-"))))
    answer[which(is.infinite(maximum) & maximum < 0)] <- -Inf
    answer
  }
  shift <- visits - length(censor_models)
  for (v in seq_len(visits)) {
    model <- treatment_models[[v]]
    signs <- 2 * data[[model$response]] - 1
    conditional <- c(paste0("b", v, "0"),
                     if (length(model$predictors)) paste0("b", v, seq_along(model$predictors)))
    marginal <- c(paste0("bs", v, "0"),
                  if (v > 1) paste0("bs", v, seq_len(v - 1)))
    log_denominator <- log_denominator + stats::plogis(sweep(
      linear_predictor(model$predictors, conditional), 2, signs, "*"), log.p = TRUE)
    log_numerator <- log_numerator + stats::plogis(sweep(
      linear_predictor(marginal_models[[v]]$predictors, marginal), 2, signs, "*"), log.p = TRUE)
    cv <- v - shift
    if (cv >= 1 && cv <= length(censor_models)) {
      predictors <- censor_models[[cv]]$predictors
      conditional <- c(paste0("s", v, "0"),
                       if (length(predictors)) paste0("s", v, seq_along(predictors)))
      marginal <- c(paste0("ts", v, "0"),
                    if (v > 1) paste0("ts", v, seq_len(v - 1)))
      log_denominator <- log_denominator + stats::plogis(
        -linear_predictor(predictors, conditional), log.p = TRUE)
      log_numerator <- log_numerator + stats::plogis(
        -linear_predictor(marginal_models[[v]]$predictors, marginal), log.p = TRUE)
    }
    weights[, v] <- exp(log_mean(log_numerator) - log_mean(log_denominator))
  }
  colnames(weights) <- paste0("visit", seq_len(visits))
  weights
}
