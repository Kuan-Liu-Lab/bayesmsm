#' Convert wide longitudinal data to person-period format for discrete-time survival
#'
#' This function reshapes a wide data set (one row per unit, one column per visit for
#' the event indicator, treatment and censoring) into person-period format (one row per
#' unit per visit interval at risk), as required by `bayesmsm_surv`. A unit contributes
#' rows from visit 1 up to and including the visit of its first event, or up to the last
#' visit before it is censored or its event indicator is missing. For example, a unit whose
#' first event occurs at visit 3 contributes three rows with event = 0, 0, 1.
#' Supply the same event columns to `bayesweight()` or `bayesweight_cen()` before
#' reshaping, so post-event measurements are excluded from the weight models too.
#' The interval ordering is covariates, treatment, censoring, then event assessment.
#' Treatment recorded after an event assessment must be shifted to the interval
#' whose outcome it precedes; reshaping does not infer or change temporal alignment.
#'
#' @param data A data frame in wide format with exactly one row per unit.
#' @param event Character vector of the per-visit event indicator columns, in temporal order
#'   (e.g. `c("Y1", "Y2", "Y3")`). `Yj = 1` if the first event occurred during interval j.
#' @param treatment Optional character vector of the per-visit treatment columns, in the same
#'   order as `event`. They are stacked into a single column named by `treatment_name`.
#' @param censor Optional character vector of the per-visit censoring indicators, in the same
#'   order as `event`. `Cj = 1` means the unit was lost to follow-up during interval j before its
#'   event status was ascertained, so interval j and later intervals are not included.
#' @param weights Optional matrix (or data frame) of interval-specific weights with one row per
#'   unit and one column per visit, such as `weights_visit` from `bayesweight` or
#'   `bayesweight_cen`. The weight for interval j is stored in the column `weights`.
#' @param id Optional name of the unit identifier column. If NULL (default), units are numbered
#'   by row and stored in a column named `id`.
#' @param baseline Optional character vector of columns (e.g. baseline covariates) to copy to
#'   every row of the unit.
#' @param time_name Name of the interval index column in the output. The default is "time".
#' @param event_name Name of the event indicator column in the output. The default is "event".
#' @param treatment_name Name of the stacked treatment column in the output. The default is "A".
#'
#' @return A data frame in person-period format with columns for the unit identifier, the
#'   interval index (1, 2, ...), the event indicator, the stacked treatment (if supplied), the
#'   interval-specific weight (if supplied) and the `baseline` columns.
#' @export
#' @md
#'
#' @examples
#' wide <- data.frame(Y1 = c(0, 0, 1), Y2 = c(0, 1, NA), Y3 = c(1, NA, NA),
#'                    A1 = c(1, 0, 1), A2 = c(1, 0, NA), A3 = c(1, NA, NA))
#' to_person_period(wide,
#'                  event = c("Y1", "Y2", "Y3"),
#'                  treatment = c("A1", "A2", "A3"))
to_person_period <- function(data,
                             event,
                             treatment = NULL,
                             censor = NULL,
                             weights = NULL,
                             id = NULL,
                             baseline = NULL,
                             time_name = "time",
                             event_name = "event",
                             treatment_name = "A") {

  data <- as.data.frame(data)
  n <- nrow(data)
  n_visits <- length(event)

  # Check inputs
  if (!is.character(event) || n_visits == 0 || anyNA(event) || !all(event %in% colnames(data))) {
    stop("All event columns must be in data.")
  }
  if (!is.null(treatment) && length(treatment) != n_visits) {
    stop("treatment must have the same length as event (one column per visit).")
  }
  if (!is.null(censor) && length(censor) != n_visits) {
    stop("censor must have the same length as event (one column per visit).")
  }
  for (columns in list(treatment, censor, baseline)) {
    if (!is.null(columns) && (!is.character(columns) || anyNA(columns) ||
                              !all(columns %in% names(data)))) {
      stop("All treatment, censor, and baseline columns must be in data.")
    }
  }
  if (!is.null(weights)) {
    weights <- as.matrix(weights)
    if (!is.numeric(weights) || nrow(weights) != n || ncol(weights) != n_visits) {
      stop("weights must have one row per unit and one column per visit.")
    }
  }
  if (!is.null(id) && (!is.character(id) || length(id) != 1 || is.na(id) || !id %in% colnames(data))) {
    stop(paste("The id variable", id, "is not found in data."))
  }
  ids <- if (is.null(id)) seq_len(n) else data[[id]]
  id_name <- if (is.null(id)) "id" else id
  if (anyNA(ids) || anyDuplicated(ids)) stop("data must have one non-missing, unique id per row.")
  baseline <- setdiff(baseline, id_name)
  output_names <- c(id_name, time_name, event_name,
                    if (!is.null(treatment)) treatment_name,
                    if (!is.null(weights)) "weights", baseline)
  if (anyNA(output_names) || any(!nzchar(output_names)) || anyDuplicated(output_names) ||
      length(time_name) != 1 || length(event_name) != 1 || length(treatment_name) != 1) {
    stop("Output column names must be non-empty and distinct, including baseline columns.")
  }

  # Determine which intervals each unit is at risk and uncensored in
  Y <- as.matrix(data[, event, drop = FALSE])
  if (!(is.numeric(Y) || is.logical(Y)) || any(!is.na(Y) & !Y %in% c(0, 1))) {
    stop("Event indicators must be 0, 1, or NA.")
  }
  if (!is.null(censor)) {
    C <- as.matrix(data[, censor, drop = FALSE])
    if (!(is.numeric(C) || is.logical(C)) || any(!is.na(C) & !C %in% c(0, 1))) {
      stop("Censoring indicators must be 0, 1, or NA.")
    }
  }
  at_risk <- matrix(FALSE, nrow = n, ncol = n_visits)
  still_followed <- rep(TRUE, n)
  for (j in seq_len(n_visits)) {
    observed <- !is.na(Y[, j])
    if (!is.null(censor)) {
      observed <- observed & !is.na(data[[censor[j]]]) & data[[censor[j]]] == 0
    }
    at_risk[, j] <- still_followed & observed
    # follow-up stops at the first event, or at the first interval not observed
    still_followed <- at_risk[, j] & Y[, j] == 0
    still_followed[is.na(still_followed)] <- FALSE
  }

  # Build the person-period rows
  rows <- which(at_risk, arr.ind = TRUE)            # columns: row (unit), col (visit)
  rows <- rows[order(rows[, 1], rows[, 2]), , drop = FALSE]
  unit <- rows[, 1]
  visit <- rows[, 2]

  out <- data.frame(ids[unit], visit, Y[rows])
  colnames(out) <- c(id_name, time_name, event_name)
  if (!is.null(treatment)) {
    out[[treatment_name]] <- as.matrix(data[, treatment, drop = FALSE])[rows]
    if (anyNA(out[[treatment_name]])) stop("Treatment must be observed in every retained interval.")
  }
  if (!is.null(weights)) {
    out$weights <- weights[rows]
    if (any(!is.finite(out$weights)) || any(out$weights < 0)) {
      stop("Weights in retained intervals must be finite and non-negative.")
    }
  }
  for (b in baseline) {
    out[[b]] <- data[[b]][unit]
  }
  rownames(out) <- NULL

  return(out)
}
