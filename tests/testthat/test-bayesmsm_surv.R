# Simulate a small discrete-time survival data set with known interval weights
sim_surv_long <- function(n = 300, seed = 101) {
  amodel <- list(
    c("(Intercept)" = 0, "L1_1" = 0.5, "L2_1" = -0.5),
    c("(Intercept)" = 0, "L1_2" = 0.5, "L2_2" = -0.5, "A_prev" = 0.3),
    c("(Intercept)" = 0, "L1_3" = 0.5, "L2_3" = -0.5, "A_prev" = 0.3))
  ymodel <- list(
    c("(Intercept)" = -1.5, "L1_1" = 0.5, "A" = -0.5),
    c("(Intercept)" = -1.5, "L1_2" = 0.5, "A" = -0.5),
    c("(Intercept)" = -1.5, "L1_3" = 0.5, "A" = -0.5))
  cmodel <- list(
    c("(Intercept)" = -2, "L1_1" = 0.3, "A" = 0.2),
    c("(Intercept)" = -2, "L1_2" = 0.3, "A" = 0.2),
    c("(Intercept)" = -2, "L1_3" = 0.3, "A" = 0.2))
  testdata <- simData(n = n, n_visits = 3, covariate_counts = c(2, 2, 2),
                      amodel = amodel, ymodel = ymodel, y_type = "survival",
                      right_censor = TRUE, cmodel = cmodel, seed = seed)
  to_person_period(testdata,
                   event = c("Y1", "Y2", "Y3"),
                   treatment = c("A1", "A2", "A3"),
                   censor = c("C1", "C2", "C3"),
                   weights = matrix(1, nrow(testdata), 3))
}

test_that("bayesmsm_surv works with no errors", {
  longdata <- sim_surv_long()
  model <- bayesmsm_surv(ymodel = event ~ factor(time) + A,
                         data = longdata,
                         id = "id",
                         time = "time",
                         weights = "weights",
                         reference = 0,
                         comparator = 1,
                         horizon = 3,
                         nboot = 10,
                         seed = 890123,
                         parallel = FALSE)

  # Check if 'model' has the correct names
  expected_names <- c('RD_mean', 'RR_mean', 'RD_sd', 'RR_sd',
                      'RD_quantile', 'RR_quantile', 'bootdata', 'risk_curve',
                      'coefficients', 'reference', 'comparator', 'horizon', 'method')
  expect_named(model, expected_names)

  # Check the bootstrap estimates
  expect_equal(nrow(model$bootdata), 10)
  expect_true(all(model$bootdata$effect_reference >= 0 & model$bootdata$effect_reference <= 1))
  expect_equal(model$bootdata$RD, model$bootdata$effect_comparator - model$bootdata$effect_reference)
  expect_equal(dim(model$risk_curve$reference), c(10, 3))

  # Cumulative risks are non-decreasing over intervals
  expect_true(all(apply(model$risk_curve$comparator, 1, function(x) all(diff(x) >= 0))))

  # Each bootstrap iteration gives a different estimate
  expect_equal(length(unique(model$bootdata$RD)), 10)

  # summary_bayesmsm works on the output
  expect_true(all(c("RD", "RR") %in% rownames(summary_bayesmsm(model))))
})

test_that("bayesmsm_surv matches a weighted pooled logistic fit with equal bootstrap weights", {
  longdata <- sim_surv_long()
  model <- bayesmsm_surv(ymodel = event ~ factor(time) + A,
                         data = longdata, id = "id", time = "time",
                         weights = "weights", horizon = 3,
                         nboot = 200, seed = 1, parallel = FALSE)
  fit <- suppressWarnings(stats::glm(event ~ factor(time) + A, family = stats::quasibinomial(),
                                     data = longdata, weights = weights))
  hazard <- function(a) stats::predict(fit, data.frame(time = 1:3, A = a), type = "response")
  rd <- (1 - prod(1 - hazard(1))) - (1 - prod(1 - hazard(0)))
  # the posterior mean is centred on the weighted point estimate
  expect_lt(abs(model$RD_mean - rd), 0.25 * model$RD_sd)
})

test_that("bayesmsm_surv checks its inputs", {
  longdata <- sim_surv_long()
  expect_error(bayesmsm_surv(event ~ factor(time) + A, data = longdata, id = "id", time = "time",
                             method = "coxph", nboot = 2, parallel = FALSE),
               "not yet implemented")
  expect_error(bayesmsm_surv(event ~ factor(time) + A, data = longdata, id = "id", time = "time",
                             horizon = 10, nboot = 2, parallel = FALSE),
               "beyond the last observed interval")
  expect_error(bayesmsm_surv(event ~ factor(time) + A, data = longdata, id = "id", time = "time",
                             weights = rep(1, 3), nboot = 2, parallel = FALSE),
               "does not match")
  expect_warning(bayesmsm_surv(event ~ factor(time) + A, data = longdata, id = "id", time = "time",
                               horizon = 3, horizon_quantiles = c(0, 0.01), nboot = 2, parallel = FALSE),
                 "percentiles of observed follow-up")
})

test_that("to_person_period stops follow-up at the first event or censoring", {
  wide <- data.frame(Y1 = c(0, 0, 1, 0), Y2 = c(0, 1, NA, NA), Y3 = c(1, NA, NA, NA),
                     C1 = c(0, 0, 0, 0), C2 = c(0, 0, NA, 1), C3 = c(0, NA, NA, NA),
                     A1 = c(1, 0, 1, 1), A2 = c(1, 0, NA, NA), A3 = c(1, NA, NA, NA))
  longdata <- to_person_period(wide,
                               event = c("Y1", "Y2", "Y3"),
                               treatment = c("A1", "A2", "A3"),
                               censor = c("C1", "C2", "C3"),
                               weights = matrix(1:12, 4, 3))
  expect_equal(longdata$id, c(1, 1, 1, 2, 2, 3, 4))
  expect_equal(longdata$time, c(1, 2, 3, 1, 2, 1, 1))
  expect_equal(longdata$event, c(0, 0, 1, 0, 1, 1, 0))
  expect_equal(longdata$weights, c(1, 5, 9, 2, 6, 3, 4))
})

test_that("simData generates discrete-time survival outcomes", {
  ymodel <- list(c("(Intercept)" = -1, "A" = -0.5), c("(Intercept)" = -1, "A" = -0.5))
  amodel <- list(c("(Intercept)" = 0), c("(Intercept)" = 0, "A_prev" = 0.3))
  testdata <- simData(n = 100, n_visits = 2, covariate_counts = c(1, 1),
                      amodel = amodel, ymodel = ymodel, y_type = "survival", seed = 1)
  expect_true(all(c("Y1", "Y2") %in% colnames(testdata)))
  expect_false("Y" %in% colnames(testdata))
  # no outcome or treatment is recorded after the first event
  expect_true(all(is.na(testdata$Y2[testdata$Y1 == 1])))
  expect_true(all(is.na(testdata$A2[testdata$Y1 == 1])))
})
