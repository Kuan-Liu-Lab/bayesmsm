test_that("survival predictions preserve splines, contrasts, and subject bootstrap weights", {
  dat <- survival_fixture()
  basis_knots <- 2
  formula <- event ~ splines::ns(time, knots = basis_knots) * A + V + group
  args <- list(ymodel = formula, data = dat, id = "id", time = "time", weights = "weights",
               reference = list(A = 0), comparator = list(A = c(1, 0)), horizon = 2,
               horizon_quantiles = c(0, 1), nboot = 8, seed = 151)
  serial <- do.call(bayesmsm_surv, c(args, list(parallel = FALSE)))
  parallel_fit <- do.call(bayesmsm_surv, c(args, list(parallel = TRUE, ncore = 2)))
  expect_equal(serial, parallel_fit, tolerance = 1e-12)

  ids <- unique(dat$id)
  set.seed(args$seed)
  u <- as.vector(MCMCpack::rdirichlet(1, rep(1, length(ids))))
  row_weights <- u[match(dat$id, ids)] * dat$weights
  fit <- glm(formula, data = dat, weights = row_weights, family = quasibinomial())
  baseline <- dat[match(ids, dat$id), ]
  expected_curve <- function(strategy) {
    predictions <- expand.grid(time = 1:2, unit = seq_along(ids))
    predictions$A <- rep(strategy, length.out = nrow(predictions))
    predictions$V <- rep(baseline$V, each = 2)
    predictions$group <- rep(baseline$group, each = 2)
    hazard <- matrix(predict(fit, newdata = predictions, type = "response"), nrow = 2)
    curves <- vapply(seq_along(ids), function(i) 1 - cumprod(1 - hazard[, i]), numeric(2))
    as.vector(curves %*% u)
  }
  expect_equal(as.vector(serial$risk_curve$reference[1, ]), expected_curve(0), tolerance = 1e-10)
  expect_equal(as.vector(serial$risk_curve$comparator[1, ]), expected_curve(c(1, 0)), tolerance = 1e-10)
  expect_equal(as.vector(serial$coefficients[1, ]), unname(coef(fit)), tolerance = 1e-10)
  expect_equal(serial$bootdata$RR, serial$bootdata$effect_comparator / serial$bootdata$effect_reference)
  expect_equal(rownames(summary_bayesmsm(serial)), c("Reference", "Comparator", "RD", "RR"))
  expect_s3_class(plot_ATE(serial, ATE = "RR"), "ggplot")
  expect_s3_class(plot_APO(serial, "effect_reference"), "ggplot")
  expect_equal(as.character(plot_est_box(serial)$data$Treatment),
               c("effect_comparator", "effect_reference", "RD", "RR"))
})

test_that("survival strategies support data frames, unsorted rows, and one interval", {
  dat <- survival_fixture()
  args <- list(ymodel = event ~ factor(time) * A, data = dat, id = "id", time = "time",
               horizon = 3, nboot = 4, seed = 451, parallel = FALSE)
  numeric_fit <- do.call(bayesmsm_surv, c(args, list(reference = 0, comparator = c(1, 0, 1))))
  frame_fit <- do.call(bayesmsm_surv, c(args, list(reference = data.frame(A = c(0, 0, 0)),
                                                 comparator = data.frame(A = c(1, 0, 1)))))
  expect_equal(frame_fit$bootdata, numeric_fit$bootdata)
  unsorted <- dat[order(dat$time, decreasing = TRUE), ]
  expect_silent(bayesmsm_surv(event ~ factor(time) + A + V, unsorted, "id", "time",
                             reference = list(A = 0), comparator = list(A = 1),
                             horizon = 3, nboot = 2, parallel = FALSE))
  one <- bayesmsm_surv(event ~ A, dat[dat$time == 1, ], "id", "time", horizon = 1,
                       nboot = 1, seed = 12, parallel = FALSE)
  expect_equal(dim(one$risk_curve$reference), c(1L, 1L))
  expect_equal(one$bootdata$effect_reference, as.vector(one$risk_curve$reference[, 1]))
})

test_that("survival fitting rejects invalid histories and strategies", {
  dat <- survival_fixture()
  run <- function(data = dat, ...) {
    bayesmsm_surv(event ~ factor(time) + A, data, "id", "time", nboot = 2, parallel = FALSE, ...)
  }
  expect_error(run(data = rbind(dat, dat[1, ])), "at most one row")
  missing_id <- dat; missing_id$id[1] <- NA
  expect_error(run(missing_id), "id variable")
  # Force an event before the last recorded interval for a unit with full follow-up.
  complete_id <- as.integer(names(which(table(dat$id) == 3))[1])
  post_event <- dat
  post_event$event[which(post_event$id == complete_id)[1]] <- 1
  expect_error(run(post_event), "end at the first event")
  gap <- dat[-which(dat$id == complete_id & dat$time == 2), ]
  expect_error(run(gap), "consecutive intervals")
  expect_error(run(weights = rep(Inf, nrow(dat))), "finite")
  expect_error(run(weights = rep(0, nrow(dat))), "positive weight")
  expect_error(run(horizon = NA_real_), "positive integer")
  expect_error(run(horizon_quantiles = c(0.8, 0.2)), "increasing probabilities")
  expect_error(run(comparator = c(1, 1, 1, 1)), "length 1 or length horizon")
  expect_error(run(reference = data.frame(A = 0)), "data frame must have horizon")
  expect_error(run(comparator = list(A = NA)), "missing values")
  changing <- dat; changing$V[changing$time == 2] <- changing$V[changing$time == 2] + 1
  expect_error(bayesmsm_surv(event ~ factor(time) + A + V, changing, "id", "time",
                            reference = list(A = 0), comparator = list(A = 1),
                            nboot = 2, parallel = FALSE), "must be constant")
})

test_that("horizon and treatment support warnings are distinct", {
  dat <- survival_fixture()
  expect_warning(bayesmsm_surv(event ~ factor(time) + A, dat, "id", "time", horizon = 1,
                               nboot = 2, parallel = FALSE), "percentiles of observed follow-up")
  expect_silent(bayesmsm_surv(event ~ factor(time) + A, dat, "id", "time", horizon = 1,
                             horizon_quantiles = c(0, 0.75), nboot = 2, parallel = FALSE))
  support_warnings <- character()
  withCallingHandlers(
    bayesmsm_surv(event ~ factor(time) + A, dat, "id", "time", comparator = 2,
                   nboot = 2, parallel = FALSE),
    warning = function(w) {
      support_warnings <<- c(support_warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_length(support_warnings, 3L)
  expect_true(all(grepl("positivity assumption", support_warnings)))
  complete_ids <- as.integer(names(which(table(dat$id) == 3)))
  full <- dat[dat$id %in% complete_ids, ]
  expect_silent(bayesmsm_surv(event ~ A, full, "id", "time", horizon = 1,
                             horizon_quantiles = c(0, 0.75), nboot = 2, parallel = FALSE))
})

test_that("person-period conversion preserves labels and validates retained rows", {
  wide <- data.frame(subject = c("p1", "p2", "p3"), V = c(2, 4, 6),
                     Y1 = c(0, NA, 1), Y2 = c(0, NA, NA),
                     A1 = c(1, NA, 0), A2 = c(0, NA, NA),
                     C1 = c(0, 1, 0), C2 = c(0, NA, NA))
  weights <- matrix(c(1, NA, 2, 3, NA, NA), nrow = 3)
  args <- list(data = wide, event = c("Y1", "Y2"), treatment = c("A1", "A2"),
               censor = c("C1", "C2"), weights = weights, id = "subject", baseline = "V")
  long <- do.call(to_person_period, args)
  expect_equal(long$subject, c("p1", "p1", "p3"))
  expect_equal(long$V, c(2, 2, 6))
  expect_equal(long$weights, c(1, 3, 2))
  invalid <- args; invalid$treatment[2] <- "unknown"
  expect_error(do.call(to_person_period, invalid), "columns must be in data")
  invalid <- args; invalid$weights[1, 2] <- -1
  expect_error(do.call(to_person_period, invalid), "finite and non-negative")
  invalid <- args; invalid$data$subject[3] <- "p1"
  expect_error(do.call(to_person_period, invalid), "unique id")
  expect_error(do.call(to_person_period, c(args, list(event_name = "V"))), "column names")
})

test_that("continuous treatments are not classified as discrete in small late risk sets", {
  dat <- rbind(
    data.frame(id = 1:30, time = 1, A = 1:30, event = as.integer(1:30 > 5 & 1:30 %% 3 == 0)),
    data.frame(id = 1:5, time = 2, A = (1:5) + 0.1, event = c(0, 1, 0, 0, 1))
  )
  expect_silent(bayesmsm_surv(event ~ A, dat, "id", "time", reference = 3.4, comparator = 4.4,
                             horizon = 2, horizon_quantiles = c(0, 1), nboot = 2,
                             seed = 183, parallel = FALSE))
})

test_that("real JAGS visit weights support follow-up ending at a first event", {
  dat <- simData(
    n = 150, n_visits = 2, covariate_counts = c(1, 1),
    amodel = list(c("(Intercept)" = 0, "L1_1" = 0.4),
                  c("(Intercept)" = 0, "L1_2" = 0.4, "A_prev" = 0.3)),
    ymodel = list(c("(Intercept)" = -1.5, "A" = -0.5),
                  c("(Intercept)" = -1.5, "A" = -0.5)),
    y_type = "survival", seed = 729
  )
  set.seed(16)
  dat <- dat[sample.int(nrow(dat)), ]
  # Convergence is not assessed by this short integration run.
  weights <- with_short_mcmc(bayesweight(
    list(A1 ~ L1_1, A2 ~ L1_2 + A1), dat,
    event = c("Y1", "Y2"),
    n.chains = 1, n.iter = 200, n.burnin = 100, n.thin = 5,
    parallel = FALSE, seed = 223
  ))
  zeros <- dat
  zeros[is.na(zeros)] <- 0
  weights_zeros <- with_short_mcmc(bayesweight(
    list(A1 ~ L1_1, A2 ~ L1_2 + A1), zeros,
    event = c("Y1", "Y2"),
    n.chains = 1, n.iter = 200, n.burnin = 100, n.thin = 5,
    parallel = FALSE, seed = 223
  ))
  expect_equal(weights_zeros$weights_visit, weights$weights_visit, tolerance = 1e-12)
  expect_equal(weights_zeros$risk_set, weights$risk_set)
  expect_equal(dim(weights$weights_visit), c(150L, 2L))
  expect_true(all(is.finite(weights$weights_visit[, 1])))
  expect_equal(is.na(weights$weights_visit[, 2]), is.na(dat$A2))
  expect_equal(as.vector(weights$weights_visit[, 2]), weights$weights)
  long <- to_person_period(dat, c("Y1", "Y2"), c("A1", "A2"), weights = weights$weights_visit)
  expect_true(all(is.finite(long$weights)))
  expect_equal(sum(long$event), sum(dat$Y1 == 1, na.rm = TRUE) + sum(dat$Y2 == 1, na.rm = TRUE))
  fit <- bayesmsm_surv(event ~ factor(time) + A, long, "id", "time", weights = "weights",
                       horizon = 2, horizon_quantiles = c(0, 1), nboot = 4,
                       seed = 392, parallel = FALSE)
  expect_true(all(is.finite(as.matrix(fit$bootdata))))
})
