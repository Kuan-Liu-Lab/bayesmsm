#' Generate synthetic longitudinal data with optional right-censoring
#'
#' This function simulates repeated measurements of normally-distributed covariates,
#' binary treatments, and end-of-study or first-event outcomes for longitudinal causal analyses.
#' When `right_censor = TRUE`, a right-censoring indicator `Cj` is generated at each visit:
#' if `Cj = 1`, all subsequent `L`, `A`, and `Y` values are set to `NA`.
#' For survival outcomes, `Yj` indicates a first event in interval j. Censoring
#' occurs before event ascertainment within the interval; after the first event,
#' all subsequent measurements are `NA`.
#' Each interval follows the ordering covariates, treatment, censoring, then event.
#' `lmodel` can introduce effects of earlier treatment on later confounders;
#' `A_prev` in a survival `ymodel` introduces treatment carryover on the event hazard.
#'
#' @param n Integer. Sample size.
#' @param n_visits Integer. Number of visits (including baseline as visit 1).
#' @param covariate_counts Integer vector of length `n_visits`. Number of covariates per visit (default: rep(2, n_visits)).
#' @param amodel List of length `n_visits`. Each element is a named numeric vector of coefficients
#'   for the logistic model of treatment `Aj` on covariates (and `A_prev` for j > 1).
#' @param ymodel Named numeric vector. Coefficients for the end-of-study outcome model.
#'   If `y_type = "binary"`, a logistic model is used; if `"continuous"`, a linear model with Gaussian noise.
#'   For `y_type = "survival"`, supply a list with one named coefficient vector
#'   per visit for the logistic event hazard on visit-specific covariates,
#'   `A_prev` (after visit 1), and current treatment `A`.
#' @param y_type Character. One of "binary", "continuous", or "survival".
#' @param right_censor Logical. If TRUE, generates `Cj` using `cmodel` at each visit.
#' @param cmodel List of length `n_visits`. Named numeric vectors for logistic censoring models
#'   at each visit, regressing `Cj` on covariates and current `Aj`.
#' @param seed Integer. Optional random seed.
#' @param lmodel Optional list with one element per visit, each a list of named
#'   coefficient vectors for that visit's covariates. Coefficients give Gaussian
#'   conditional means (innovation standard deviation 1) using `(Intercept)`,
#'   previously generated wide-format columns, and `A_prev` after visit 1.
#'   For example, a visit-2 covariate can use `c("A_prev" = 0.8, "L1_1" = 0.4)`
#'   to simulate treatment-confounder feedback. NULL retains independent standard
#'   normal covariates and preserves the existing simulation behavior.
#' @importFrom stats rnorm rbinom model.frame model.matrix na.pass
#' @return A `data.frame` with columns `Lk_j`, `Aj`, optional `Cj`, and `Y`.
#'   For survival outcomes, `Y1`, ..., `Yn_visits` replace the final `Y` column.
#' @export
simData <- function(n,
                    n_visits,
                    covariate_counts = rep(2, n_visits),
                    amodel,
                    ymodel,
                    y_type = c("binary", "continuous", "survival"),
                    right_censor = FALSE,
                    cmodel = NULL,
                    seed = NULL,
                    lmodel = NULL) {
  if (!is.null(seed)) set.seed(seed)
  y_type <- match.arg(y_type)
  if (!is.null(lmodel) && (!is.list(lmodel) || length(lmodel) != n_visits)) {
    stop("lmodel must be a list with one element per visit.")
  }
  if (y_type == "survival" && (!is.list(ymodel) || length(ymodel) < n_visits)) {
    stop("For y_type = 'survival', provide ymodel as a list of length >= n_visits.")
  }
  expit <- function(x) exp(x) / (1 + exp(x))

  # track censoring
  censored <- rep(FALSE, n)
  visit_data <- vector("list", n_visits)
  Aj_prev <- NULL

  for (j in seq_len(n_visits)) {
    # simulate covariates
    p_cov <- covariate_counts[j]
    L <- as.data.frame(matrix(rnorm(n * p_cov), nrow = n,
                              dimnames = list(NULL, paste0("L", seq_len(p_cov), "_", j))))
    if (!is.null(lmodel) && !is.null(lmodel[[j]])) {
      models <- lmodel[[j]]
      if (!is.list(models) || length(models) != p_cov) {
        stop("Each non-NULL lmodel visit must contain one coefficient vector per covariate.")
      }
      history <- data.frame(row.names = seq_len(n))
      if (j > 1) {
        history <- do.call(cbind, visit_data[seq_len(j - 1)])
        history$A_prev <- Aj_prev
      }
      history[["(Intercept)"]] <- 1
      for (k in seq_len(p_cov)) {
        coefficients <- models[[k]]
        if (!is.numeric(coefficients) || any(!is.finite(coefficients)) ||
            is.null(names(coefficients)) || anyNA(names(coefficients)) ||
            anyDuplicated(names(coefficients)) || !all(names(coefficients) %in% names(history))) {
          stop("lmodel coefficients must be finite, named, and refer only to past columns or (Intercept).")
        }
        L[[k]] <- L[[k]] + as.vector(as.matrix(history[, names(coefficients), drop = FALSE]) %*% coefficients)
      }
    }
    L[censored, ] <- NA

    # treatment model
    dfA <- L
    if (j > 1) dfA$A_prev <- Aj_prev
    # keep censored rows (as NA) so rows stay aligned with people
    X_A <- model.matrix(~ ., data = model.frame(~ ., data = dfA, na.action = na.pass))
    coefA <- rep(0, ncol(X_A)); names(coefA) <- colnames(X_A)
    coefA[names(amodel[[j]])] <- amodel[[j]]
    pA <- expit(X_A %*% coefA)
    A_j <- rep(NA_integer_, n)
    A_j[!censored] <- rbinom(sum(!censored), 1, pA[!censored])

    # censoring model (if requested)
    if (right_censor) {
      if (is.null(cmodel) || length(cmodel) < j) {
        stop("Provide cmodel list of length >= n_visits when right_censor=TRUE.")
      }
      dfC <- dfA; dfC$A <- A_j
      X_C <- model.matrix(~ ., data = model.frame(~ ., data = dfC, na.action = na.pass))
      coefC <- rep(0, ncol(X_C)); names(coefC) <- colnames(X_C)
      coefC[names(cmodel[[j]])] <- cmodel[[j]]
      pC <- expit(X_C %*% coefC)
      C_j <- rep(NA_integer_, n)
      C_j[!censored] <- rbinom(sum(!censored), 1, pC[!censored])
      censored <- censored | (C_j == 1)
    }

    # Simulate first events only while at risk and uncensored.
    if (y_type == "survival") {
      dfY <- dfA; dfY$A <- A_j
      X_Yj <- model.matrix(~ ., data = model.frame(~ ., data = dfY, na.action = na.pass))
      coefYj <- rep(0, ncol(X_Yj)); names(coefYj) <- colnames(X_Yj)
      coefYj[names(ymodel[[j]])] <- ymodel[[j]]
      pY <- expit(X_Yj %*% coefYj)
      Y_j <- rep(NA_integer_, n)
      Y_j[!censored] <- rbinom(sum(!censored), 1, pY[!censored])
      censored <- censored | (!is.na(Y_j) & Y_j == 1)
    }

    # store
    df_j <- L
    df_j[[paste0("A", j)]] <- A_j
    if (right_censor) df_j[[paste0("C", j)]] <- C_j
    if (y_type == "survival") df_j[[paste0("Y", j)]] <- Y_j
    visit_data[[j]] <- df_j
    Aj_prev <- A_j
  }

  # combine visits
  df <- do.call(cbind, visit_data)
  if (y_type == "survival") return(df)

  # outcome model
  X_Y <- model.matrix(~ ., data = model.frame(~ ., data = df, na.action = na.pass))
  coefY <- rep(0, ncol(X_Y)); names(coefY) <- colnames(X_Y)
  coefY[names(ymodel)] <- ymodel
  lpY <- as.vector(X_Y %*% coefY)
  Y <- rep(NA_real_, n)
  if (y_type == "binary") {
    Y[!censored] <- rbinom(sum(!censored), 1, expit(lpY[!censored]))
  } else {
    Y[!censored] <- lpY[!censored] + rnorm(sum(!censored))
  }
  df$Y <- Y
  return(df)
}
