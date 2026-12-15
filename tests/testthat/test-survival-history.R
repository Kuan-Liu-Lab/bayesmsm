test_that("a lagged-treatment MSM recovers a known carryover effect", {
  patterns <- expand.grid(A1 = 0:1, A2 = 0:1)
  wide <- do.call(rbind, lapply(seq_len(nrow(patterns)), function(k) {
    dat <- patterns[rep(k, 200), ]
    dat$Y1 <- as.integer(seq_len(200) <= 20)
    dat$Y2 <- 0L
    dat$Y2[seq_len(if (patterns$A1[k]) 27 else 63) + 20] <- 1L
    dat$Y2[dat$Y1 == 1] <- NA
    dat$A2[dat$Y1 == 1] <- NA
    dat
  }))
  long <- to_person_period(wide, c("Y1", "Y2"), c("A1", "A2"))
  long$lagA <- ifelse(long$time == 1, 0, wide$A1[long$id])
  # Equal bootstrap weights make this an exact population-probability oracle.
  local_mocked_bindings(rdirichlet = function(n, alpha) {
    matrix(1 / length(alpha), nrow = n, ncol = length(alpha))
  }, .package = "bayesmsm")
  history <- bayesmsm_surv(event ~ factor(time) + A + lagA, long, "id", "time",
                            reference = list(A = 0, lagA = c(0, 0)),
                            comparator = list(A = 1, lagA = c(0, 1)),
                            horizon = 2, nboot = 2, parallel = FALSE)
  current <- bayesmsm_surv(event ~ factor(time) + A, long, "id", "time",
                            horizon = 2, nboot = 2, parallel = FALSE)
  expect_equal(history$RD_mean, -0.18, tolerance = 1e-8)
  expect_equal(history$bootdata$effect_reference, rep(0.415, 2), tolerance = 1e-8)
  expect_equal(history$bootdata$effect_comparator, rep(0.235, 2), tolerance = 1e-8)
  expect_equal(current$RD_mean, 0, tolerance = 1e-8)
})

test_that("simData can generate treatment-confounder feedback without changing defaults", {
  args <- list(n = 400, n_visits = 2, covariate_counts = c(1, 1),
               amodel = list(c("(Intercept)" = 0),
                              c("(Intercept)" = 0, "L1_2" = 0.8, "A_prev" = 0.6)),
               ymodel = list(c("(Intercept)" = -100),
                              c("(Intercept)" = -2, "A_prev" = -0.7, "A" = -0.3, "L1_2" = 0.4)),
               y_type = "survival", seed = 715)
  independent <- do.call(simData, args)
  feedback <- do.call(simData, c(args, list(lmodel = list(NULL,
      list(c("(Intercept)" = 0, "A_prev" = 0.8, "L1_1" = 0.4))))))
  expect_equal(feedback$L1_1, independent$L1_1)
  expect_equal(feedback$A1, independent$A1)
  expect_equal(feedback$L1_2 - independent$L1_2,
               0.8 * feedback$A1 + 0.4 * feedback$L1_1, tolerance = 1e-12)
  expect_error(do.call(simData, c(args, list(lmodel = list(NULL)))), "one element per visit")
  expect_error(do.call(simData, c(args, list(lmodel = list(NULL, list(c(A2 = 1)))))),
               "refer only to past columns")
})
