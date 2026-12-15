#' Bayesian Marginal Structural Model for Discrete-Time Survival Outcomes
#'
#' This function performs Bayesian non-parametric bootstrap to estimate the causal
#' effect of a treatment strategy on the cumulative risk of a first event by a
#' specified time horizon, using a weighted pooled logistic regression marginal
#' structural model fitted to person-period data.
#'
#' The outcome model is a discrete-time hazard model,
#' \deqn{logit\{h_j(\bar a)\} = \alpha_j + g_\beta(\bar a_j, j),}
#' where \eqn{h_j(\bar a) = P(T^{\bar a} = j \mid T^{\bar a} \ge j)}. Each row of
#' `data` is one interval j during which a unit was event-free at the start and
#' uncensored, with outcome 1 if the first event occurred during that interval and 0
#' otherwise. A unit whose first event occurs in interval 3 contributes rows 0, 0, 1.
#'
#' In each bootstrap iteration, every unit receives one Bayesian bootstrap weight
#' drawn from a Dirichlet(1, ..., 1) distribution. This weight is shared across all of
#' the unit's rows and multiplied by the row's interval-specific treatment (and
#' censoring) weight, and the pooled logistic model is refitted. The hazards under
#' each strategy are then predicted for intervals 1 to `horizon`, and the cumulative
#' risk is calculated as \eqn{R_{\bar a}(J) = 1 - \prod_{j=1}^{J}\{1 - h_j(\bar a)\}},
#' assuming no competing events. The risk difference and risk ratio at the horizon
#' are calculated within each iteration. If the outcome model includes baseline
#' covariates, the risks are standardized over their distribution in each iteration.
#' Standardization represents units present in `data`; units with no observed
#' person-period rows are not represented.
#' For strategy variables with at most ten distinct observed values, a separate
#' warning identifies strategy values absent from an interval's risk set.
#'
#' The exponentiated treatment coefficient is an interval event odds ratio,
#' not a hazard ratio. Raw model coefficients are stored in `coefficients`;
#' the reported causal contrasts are risk differences and risk ratios.
#'
#' Using only current treatment in `ymodel` assumes that earlier treatment has
#' no additional effect on the current counterfactual hazard. A treatment-by-time
#' interaction does not relax that treatment-history assumption. For carryover,
#' create lagged or cumulative treatment columns and include them in `ymodel`.
#' Set every treatment-history column coherently in both strategy lists; the
#' function does not derive lagged or cumulative columns from a strategy's `A`.
#' For example, with no treatment before baseline and horizon 3, never treated is
#' `list(A = 0, lagA = c(0, 0, 0))` and always treated is
#' `list(A = 1, lagA = c(0, 1, 1))`.
#'
#' Treatment must precede the outcome it is used to predict. The supplied
#' simulation and reshaping conventions order covariates, treatment, censoring,
#' and event ascertainment within each interval. If treatment is decided after
#' the event assessment at a visit, align the previous treatment with the current
#' event and align the assignment weights and confounders to that treatment time.
#'
#' @param ymodel Model statement for the discrete-time hazard, with the event indicator on
#'   the left-hand side, e.g. `event ~ factor(time) + A` or `event ~ factor(time) * A`.
#' @param data Data frame in person-period format (one row per unit per interval at risk),
#'   for example from `to_person_period`. Each unit must have consecutive intervals
#'   starting at 1, with follow-up ending at its first event. Variables not set by
#'   the strategies must be baseline covariates, constant within each unit.
#' @param id Character string giving the name of the unit identifier column.
#' @param time Character string giving the name of the interval index column (1, 2, ...).
#' @param weights Interval-specific weights, one per row: either the name of a column in `data`
#'   or a numeric vector of length `nrow(data)`. The weight for interval j is the cumulative
#'   treatment weight, multiplied by the cumulative censoring weight if applicable, through
#'   interval j (e.g. `weights_visit` from `bayesweight` or `bayesweight_cen`). The default is
#'   NULL, which gives every row a weight of 1.
#' @param reference Treatment strategy used as the reference for the risk difference and risk ratio.
#'   Either a named list with one element per treatment variable in `ymodel`, each of length 1
#'   (constant over intervals) or of length `horizon` (one value per interval); a data frame with
#'   `horizon` rows and one column per treatment variable; or, if `ymodel` has a single variable
#'   other than `time`, a numeric value or vector of length `horizon`. The default is 0 (never treated).
#' @param comparator Treatment strategy used as the comparator, specified as for `reference`.
#'   The default is 1 (always treated).
#' @param horizon Integer time horizon J at which the cumulative risks are compared. The default is
#'   NULL, which uses `max(data[[time]])`. A warning is given if the horizon is outside the
#'   `horizon_quantiles` of the units' observed follow-up (the last interval each unit is
#'   observed in), where estimates may rest on few units or on extrapolation and the positivity
#'   assumption is more likely to be violated.
#' @param method Character string specifying the outcome model. The default is "pooled_logistic".
#'   "coxph" is reserved for a future Cox marginal structural model and is not yet implemented.
#' @param horizon_quantiles Numeric vector of two probabilities giving the range of observed
#'   follow-up times within which the horizon is expected to fall. The default is c(0.25, 0.75).
#'   A lower probability of 0 disables the lower warning; an upper probability of
#'   1 disables the upper warning. Use c(0, 0.75) to check only the upper bound.
#' @param nboot Integer specifying the number of bootstrap iterations. The default is 1000.
#' @param seed Starting seed for simulations and bootstrapping. The default is NULL.
#' @param parallel Logical scalar indicating whether to parallelize bootstrapping to multiple cores. The default is TRUE.
#' @param ncore Integer specifying the number of CPU cores to use in parallel simulation. This argument is required when parallel is set to TRUE, and the default is 4.
#'
#' @return A list containing: `RD_mean`, `RR_mean`, the means of the bootstrap estimates of the
#'   risk difference and risk ratio at the horizon; `RD_sd`, `RR_sd`, their standard deviations;
#'   `RD_quantile`, `RR_quantile`, their 95\% quantiles; `bootdata`, a data frame of bootstrap
#'   estimates with columns `effect_reference` and `effect_comparator` (cumulative risks at the
#'   horizon under each strategy), `RD` and `RR`; `risk_curve`, a list with matrices `reference`
#'   and `comparator` of the bootstrap cumulative risks at each interval up to the horizon (one row
#'   per iteration); `coefficients`, a matrix of the pooled logistic coefficients in each iteration;
#'   `reference` and `comparator`, the strategies; `horizon`; and `method`.
#'
#' @importFrom foreach "%dopar%"
#' @import doParallel
#' @import parallel
#' @importFrom MCMCpack rdirichlet
#' @importFrom stats as.formula delete.response glm.fit model.frame model.matrix model.response quantile quasibinomial sd terms var .getXlevels
#'
#' @export
#' @md
#'
#' @examples
#' # 1) Simulate a small discrete-time survival data set over 3 visits
#' amodel <- list(
#'   c("(Intercept)" = 0, "L1_1" = 0.5, "L2_1" = -0.5),
#'   c("(Intercept)" = 0, "L1_2" = 0.5, "L2_2" = -0.5, "A_prev" = 0.3),
#'   c("(Intercept)" = 0, "L1_3" = 0.5, "L2_3" = -0.5, "A_prev" = 0.3))
#' ymodel <- list(
#'   c("(Intercept)" = -2, "L1_1" = 0.5, "A" = -0.5),
#'   c("(Intercept)" = -2, "L1_2" = 0.5, "A" = -0.5),
#'   c("(Intercept)" = -2, "L1_3" = 0.5, "A" = -0.5))
#' testdata <- simData(n = 200, n_visits = 3, covariate_counts = c(2, 2, 2),
#'                     amodel = amodel, ymodel = ymodel, y_type = "survival",
#'                     seed = 123)
#' # 2) Reshape to person-period format (unit weights for illustration)
#' longdata <- to_person_period(testdata,
#'                              event = c("Y1", "Y2", "Y3"),
#'                              treatment = c("A1", "A2", "A3"),
#'                              weights = matrix(1, nrow(testdata), 3))
#' # 3) Fit the weighted pooled logistic MSM and compare always vs never treated at visit 3
#' model <- bayesmsm_surv(ymodel = event ~ factor(time) + A,
#'                        data = longdata,
#'                        id = "id",
#'                        time = "time",
#'                        weights = "weights",
#'                        reference = 0,
#'                        comparator = 1,
#'                        horizon = 3,
#'                        nboot = 10,
#'                        seed = 890123,
#'                        parallel = FALSE)
#' summary_bayesmsm(model)
bayesmsm_surv <- function(ymodel,
                          data,
                          id,
                          time,
                          weights = NULL,
                          reference = 0,  # An example of never treated
                          comparator = 1, # An example of always treated
                          horizon = NULL,
                          method = "pooled_logistic", # "pooled_logistic" or "coxph"
                          horizon_quantiles = c(0.25, 0.75),
                          nboot = 1000,
                          seed = NULL,
                          parallel = TRUE,
                          ncore = 4){

  # Check method validity
  if (!is.character(method) || length(method) != 1 || is.na(method) ||
      !method %in% c("pooled_logistic", "coxph")) {
    stop("Invalid method. Choose either 'pooled_logistic' or 'coxph'.")
  }
  if (method == "coxph") {
    stop("method = 'coxph' is not yet implemented. The current version only handles method = 'pooled_logistic'.")
  }

  # Check the data and the id and time variables
  data <- as.data.frame(data)
  if (nrow(data) == 0) stop("data must contain at least one person-period row.")
  if (!is.character(id) || length(id) != 1 || is.na(id) ||
      !is.character(time) || length(time) != 1 || is.na(time) || id == time) {
    stop("id and time must name distinct columns in data.")
  }
  if (!id %in% colnames(data)) {
    stop(paste("The id variable", id, "is not found in the dataset."))
  }
  if (!time %in% colnames(data)) {
    stop(paste("The time variable", time, "is not found in the dataset."))
  }
  time_values <- data[[time]]
  if (!is.numeric(time_values) || any(!is.finite(time_values)) ||
      any(time_values < 1) || any(time_values != round(time_values))) {
    stop("The time variable must contain positive integers (1, 2, ...) indexing the intervals.")
  }
  if (anyNA(data[[id]])) stop("The id variable must contain no missing values.")
  if (anyDuplicated(data[c(id, time)])) stop("Each unit must have at most one row per interval.")
  if (!is.numeric(nboot) || length(nboot) != 1 || !is.finite(nboot) ||
      nboot < 1 || nboot != round(nboot)) stop("nboot must be a positive integer.")
  if (!is.logical(parallel) || length(parallel) != 1 || is.na(parallel)) {
    stop("parallel must be TRUE or FALSE.")
  }
  if (parallel && (!is.numeric(ncore) || length(ncore) != 1 ||
                   !is.finite(ncore) || ncore < 1 || ncore != round(ncore))) {
    stop("ncore must be a positive integer.")
  }
  if (!is.numeric(horizon_quantiles) || length(horizon_quantiles) != 2 ||
      any(!is.finite(horizon_quantiles)) || any(horizon_quantiles < 0 | horizon_quantiles > 1) ||
      horizon_quantiles[1] > horizon_quantiles[2]) {
    stop("horizon_quantiles must be two increasing probabilities between 0 and 1.")
  }

  # Interval-specific weights, one per row
  if (is.null(weights)) {
    w_row <- rep(1, nrow(data))
  } else if (is.character(weights) && length(weights) == 1) {
    if (!weights %in% colnames(data)) {
      stop(paste("The weights variable", weights, "is not found in the dataset."))
    }
    w_row <- data[[weights]]
  } else {
    w_row <- weights
  }
  # return error message if the input weight vector has different length comparing to the data;
  if (length(w_row) != nrow(data)) {
    stop("The length of the weight vector does not match the number of rows in data.")
  }
  if (!is.numeric(w_row) || any(!is.finite(w_row)) || any(w_row < 0) || !any(w_row > 0)) {
    stop("The weights must be finite, non-negative numeric values, with at least one positive weight.")
  }

  # Outcome model: design matrix and event indicator
  mf <- model.frame(ymodel, data = data, na.action = "na.fail")
  model_terms <- terms(mf)
  Y <- model.response(mf)
  if (!(is.numeric(Y) || is.logical(Y)) || !is.null(dim(Y)) || !all(Y %in% c(0, 1))) {
    stop("The outcome in ymodel must be a binary (0/1) event indicator.")
  }
  X <- model.matrix(model_terms, mf)
  if (any(!is.finite(X))) stop("The outcome model must have finite predictor values.")
  if (!is.null(stats::model.offset(mf))) stop("Offsets are not supported in ymodel.")
  xlevels <- .getXlevels(model_terms, mf)

  # Units: one Bayesian bootstrap weight per unit, shared across the unit's rows
  ids <- unique(data[[id]])
  n_id <- length(ids)
  row_unit <- match(data[[id]], ids)
  rows_by_unit <- split(seq_len(nrow(data)), factor(row_unit, levels = seq_len(n_id)))
  rows_by_unit <- lapply(rows_by_unit, function(rows) {
    rows <- rows[order(time_values[rows])]
    if (any(time_values[rows] != seq_along(rows))) {
      stop("Each unit must have consecutive intervals starting at 1.")
    }
    if (any(Y[rows[-length(rows)]] == 1)) {
      stop("Follow-up must end at the first event for every unit.")
    }
    rows
  })

  # Time horizon and positivity check
  followup <- as.vector(tapply(time_values, row_unit, max))
  if (is.null(horizon)) {
    horizon <- max(time_values)
  }
  if (!is.numeric(horizon) || length(horizon) != 1 || !is.finite(horizon) ||
      horizon < 1 || horizon != round(horizon)) {
    stop("horizon must be a single positive integer.")
  }
  if (horizon > max(time_values)) {
    stop(paste("horizon =", horizon, "is beyond the last observed interval (", max(time_values), ")."))
  }
  missing_intervals <- setdiff(seq_len(horizon), unique(time_values))
  if (length(missing_intervals) > 0) {
    stop(paste("No rows are observed for interval(s)", paste(missing_intervals, collapse = ", "), "before the horizon."))
  }
  followup_range <- quantile(followup, probs = horizon_quantiles, names = FALSE)
  if ((horizon_quantiles[1] > 0 && horizon < followup_range[1]) ||
      (horizon_quantiles[2] < 1 && horizon > followup_range[2])) {
    warning(paste0("The horizon (", horizon, ") is outside the ",
                   100 * horizon_quantiles[1], "th-", 100 * horizon_quantiles[2],
                   "th percentiles of observed follow-up (", followup_range[1], "-", followup_range[2],
                   "). Estimates at this horizon may rest on few units or on extrapolation; check the positivity assumption."))
  }

  # Variables in the outcome model other than the event and time
  model_vars <- intersect(all.vars(delete.response(model_terms)), names(data))
  other_vars <- setdiff(model_vars, time)

  # Convert a treatment strategy to a data frame with one row per interval
  strategy_frame <- function(strategy, label) {
    if (is.data.frame(strategy)) {
      if (nrow(strategy) != horizon) {
        stop(paste0("The ", label, " strategy data frame must have horizon (", horizon, ") rows."))
      }
      strategy <- as.list(strategy)
    } else if (is.numeric(strategy)) {
      if (length(other_vars) != 1) {
        stop(paste0("The ", label, " strategy must be a named list or data frame when ymodel has more than one variable other than ", time, "."))
      }
      strategy <- stats::setNames(list(strategy), other_vars)
    }
    if (!is.list(strategy) || length(strategy) == 0 || is.null(names(strategy)) ||
        anyDuplicated(names(strategy)) || !all(names(strategy) %in% other_vars)) {
      stop(paste0("The ", label, " strategy must name variables in ymodel: ", paste(other_vars, collapse = ", "), "."))
    }
    out <- data.frame(row.names = seq_len(horizon))
    for (v in names(strategy)) {
      values <- strategy[[v]]
      if (length(values) == 1) {
        values <- rep(values, horizon)
      } else if (length(values) != horizon) {
        stop(paste0("The ", label, " strategy for ", v, " must have length 1 or length horizon (", horizon, ")."))
      }
      if (anyNA(values)) stop(paste0("The ", label, " strategy must contain no missing values."))
      out[[v]] <- values[seq_len(horizon)]
    }
    out
  }
  ref_frame <- strategy_frame(reference, "reference")
  comp_frame <- strategy_frame(comparator, "comparator")
  if (!identical(sort(names(ref_frame)), sort(names(comp_frame)))) {
    stop("reference and comparator must specify the same treatment variables.")
  }
  strategy_vars <- names(ref_frame)

  # Positivity check: is each strategy value observed among those at risk in each interval?
  for (v in strategy_vars) {
    discrete <- length(unique(data[[v]])) <= 10
    for (j in seq_len(horizon)) {
      observed_values <- unique(data[[v]][time_values == j & w_row > 0])
      for (s in list(ref_frame, comp_frame)) {
        if (!s[[v]][j] %in% observed_values && discrete) {
          warning(paste0("No unit at risk in interval ", j, " has ", v, " = ", s[[v]][j],
                         ". The positivity assumption is violated for this strategy."))
        }
      }
    }
  }

  # Baseline covariates (not set by the strategies) are standardized over the units
  baseline_vars <- setdiff(other_vars, strategy_vars)
  if (length(baseline_vars) > 0) {
    for (v in baseline_vars) {
      if (any(vapply(rows_by_unit, function(rows) length(unique(data[[v]][rows])) != 1, logical(1)))) {
        stop(paste0("Baseline covariate ", v, " must be constant within each unit or set by both strategies."))
      }
    }
    first_row <- vapply(rows_by_unit, function(rows) rows[1], integer(1))
    baseline <- data[first_row, baseline_vars, drop = FALSE]
  } else {
    baseline <- NULL
  }
  n_pred <- if (is.null(baseline)) 1 else n_id

  # Design matrix for predicting the hazards under a strategy, for intervals 1 to horizon
  prediction_matrix <- function(strategy) {
    newdata <- data.frame(rep(seq_len(horizon), times = n_pred))
    colnames(newdata) <- time
    for (v in strategy_vars) {
      newdata[[v]] <- rep(strategy[[v]], times = n_pred)
    }
    if (!is.null(baseline)) {
      for (v in baseline_vars) {
        newdata[[v]] <- rep(baseline[[v]], each = horizon)
      }
    }
    tt <- delete.response(model_terms)
    pred <- model.matrix(tt, model.frame(tt, newdata, xlev = xlevels, na.action = "na.fail"),
                         contrasts.arg = attr(X, "contrasts"))
    if (!identical(colnames(pred), colnames(X)) || any(!is.finite(pred))) {
      stop("The treatment strategies must produce a finite design matrix matching ymodel.")
    }
    pred
  }
  X_ref <- prediction_matrix(ref_frame)
  X_comp <- prediction_matrix(comp_frame)

  # Cumulative risk at intervals 1 to horizon, averaged over units with weights u
  cumulative_risk <- function(Xnew, beta, u) {
    hazard <- matrix(stats::plogis(Xnew %*% beta), nrow = horizon, ncol = n_pred)
    risk <- -expm1(apply(log1p(-hazard), 2, cumsum))
    risk <- matrix(risk, nrow = horizon, ncol = n_pred)
    if (n_pred == 1) as.vector(risk) else as.vector(risk %*% u)
  }

  # Fit the weighted pooled logistic model and estimate the risks in one bootstrap iteration
  boot_iteration <- function(u) {
    fit <- stats::glm.fit(x = X, y = Y, weights = u[row_unit] * w_row,
                          family = stats::quasibinomial())
    beta <- fit$coefficients
    if (any(is.na(beta))) {
      stop("Some coefficients of the pooled logistic model are not estimable. Check ymodel for collinear terms.")
    }
    risk_ref <- cumulative_risk(X_ref, beta, u)
    risk_comp <- cumulative_risk(X_comp, beta, u)
    c(risk_ref, risk_comp, beta)
  }

  # Define seed and bootstrap sampling weights matrix (alpha), one weight per unit
  if(!is.null(seed)){
    set.seed(seed)
  }
  alpha <- matrix(NA, nrow = n_id, ncol = nboot)
  for (i in 1:nboot){
    alpha[,i] <- as.numeric(rdirichlet(1, rep(1.0, n_id)))
  }

  # Parallel computing for bootstrapping
  if (parallel == TRUE){
    cl <- parallel::makeCluster(ncore)
    on.exit({
      parallel::stopCluster(cl)
      foreach::registerDoSEQ()
    }, add = TRUE)
    doParallel::registerDoParallel(cl)
    results <- foreach::foreach(i = 1:nboot,
                                .combine = 'rbind') %dopar% {
                                  boot_iteration(alpha[, i])
                                }
  } else if (parallel == FALSE) {
    results <- matrix(NA, nrow = nboot, ncol = 2 * horizon + ncol(X))
    for (j in 1:nboot) {
      results[j, ] <- boot_iteration(alpha[, j])
    }
  }
  results <- matrix(results, nrow = nboot)

  # Cumulative risk curves, risks at the horizon, RD and RR
  risk_curve_ref <- results[, seq_len(horizon), drop = FALSE]
  risk_curve_comp <- results[, horizon + seq_len(horizon), drop = FALSE]
  colnames(risk_curve_ref) <- colnames(risk_curve_comp) <- paste0(time, seq_len(horizon))
  coefficients <- results[, 2 * horizon + seq_len(ncol(X)), drop = FALSE]
  colnames(coefficients) <- colnames(X)

  effect_reference <- risk_curve_ref[, horizon]
  effect_comparator <- risk_curve_comp[, horizon]
  bootest_RD <- effect_comparator - effect_reference
  bootest_RR <- effect_comparator / effect_reference

  #saving output;
  return(list(
    RD_mean = mean(bootest_RD),
    RR_mean = mean(bootest_RR),
    RD_sd = sqrt(var(bootest_RD)),
    RR_sd = sqrt(var(bootest_RR)),
    RD_quantile = quantile(bootest_RD, probs = c(0.025, 0.975)),
    RR_quantile = quantile(bootest_RR, probs = c(0.025, 0.975)),
    bootdata = data.frame(
      effect_reference = effect_reference,
      effect_comparator = effect_comparator,
      RD = bootest_RD,
      RR = bootest_RR
    ),
    risk_curve = list(reference = risk_curve_ref,
                      comparator = risk_curve_comp),
    coefficients = coefficients,
    reference = reference,
    comparator = comparator,
    horizon = horizon,
    method = method
  ))
}
