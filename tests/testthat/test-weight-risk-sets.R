risk_set_fixture <- function(censoring = FALSE) {
  dat <- data.frame(A1 = c(0, 1, 1, 0, 1, 0, 1, 0),
                    L1 = seq(-0.7, 0.7, length.out = 8),
                    Y1 = c(1, 0, 0, 0, 0, 1, 0, 0), C1 = 0,
                    A2 = c(NA, 0, 1, 1, 0, NA, 1, 1),
                    L2 = c(NA, 0.2, -0.3, 0.4, 0.1, NA, -0.2, 0.3),
                    Y2 = c(NA, 0, 1, 0, 0, NA, 0, 1),
                    C2 = c(NA, 0, 0, 0, 1, NA, 0, 0))
  if (censoring) {
    dat$C1[4] <- 1
    dat[4, c("A2", "L2", "Y2", "C2")] <- NA
  } else dat$C2[5] <- 0
  dat
}

test_that("event-free risk sets are invariant to post-event zeros in both functions", {
  posterior <- matrix(c(b10 = -0.2, b11 = 0.3, bs10 = 0.1,
                         b20 = 0.2, b21 = -0.4, b22 = 0.1, bs20 = 0.3, bs21 = -0.2,
                         s10 = -2, s11 = 0.2, s12 = 0.1, ts10 = -1.8,
                         s20 = -2, s21 = 0.2, s22 = 0.1, ts20 = -1.8, ts21 = 0.2), nrow = 1,
                      dimnames = list(NULL, c("b10", "b11", "bs10", "b20", "b21", "b22", "bs20", "bs21",
                                              "s10", "s11", "s12", "ts10", "s20", "s21", "s22", "ts20", "ts21")))
  posterior <- posterior[c(1, 1), , drop = FALSE]
  prepared <- NULL
  local_weight_posterior(posterior, function(x) prepared <<- x)
  for (censoring in c(FALSE, TRUE)) {
    dat <- risk_set_fixture(censoring)
    filled <- dat
    filled[is.na(filled)] <- 0
    original <- filled
    args <- list(trtmodel.list = list(A1 ~ L1, A2 ~ L2 + A1),
                 event = c("Y1", "Y2"), n.chains = 1, parallel = FALSE)
    fun <- bayesweight
    if (censoring) {
      fun <- bayesweight_cen
      args$cenmodel.list <- list(C1 ~ L1 + A1, C2 ~ L2 + A2)
    }
    expected <- do.call(fun, c(args, list(data = dat)))
    prepared_na <- prepared
    actual <- do.call(fun, c(args, list(data = filled)))
    expected_risk <- cbind(visit1 = rep(TRUE, 8), visit2 = dat$Y1 == 0 & dat$C1 == 0)
    expect_equal(actual$risk_set, expected_risk)
    expect_equal(prepared, prepared_na)
    expect_equal(prepared$N1, 8)
    expect_equal(prepared$N2, if (censoring) 5 else 6)
    expect_equal(actual$weights_visit, expected$weights_visit)
    expect_equal(which(is.na(actual$weights)), which(!expected_risk[, 2]))
    expect_true(all(is.finite(actual$weights_visit[, 1])))
    expect_true(actual$risk_set[3, 2]) # The event interval itself is retained.
    expect_identical(filled, original)
    without_event <- do.call(fun, c(args[names(args) != "event"], list(data = filled)))
    expect_gt(sum(without_event$risk_set[, 2]), sum(actual$risk_set[, 2]))
  }
})

test_that("event arguments and empty risk sets are validated before JAGS", {
  dat <- risk_set_fixture()
  run <- function(event, data = dat) bayesweight(list(A1 ~ L1, A2 ~ L2), data,
                                                event = event, n.chains = 1, parallel = FALSE)
  expect_error(run("Y1"), "one distinct event column per treatment visit")
  expect_error(run(c("Y1", "unknown")), "event column")
  expect_error(run(c("Y1", "Y1")), "distinct")
  expect_error(run(c("A1", "A2")), "event column")
  invalid <- dat; invalid$Y1[2] <- 2
  expect_error(run(c("Y1", "Y2"), invalid), "indicators must be 0, 1, or NA")
  invalid <- dat; invalid$Y1 <- 1
  expect_error(run(c("Y1", "Y2"), invalid), "at least one observed unit in its risk set")
})

test_that("predictive ratios remain stable for rare histories and one unit", {
  dat <- data.frame(A1 = 1, A2 = 1, A3 = 1)
  posterior <- rbind(c(b10 = -1000, bs10 = -1001, b20 = -1000,
                       bs20 = -1001, bs21 = 0, b30 = -1000, bs30 = -1001, bs31 = 0, bs32 = 0),
                    c(b10 = -1002, bs10 = -1003, b20 = -1002,
                       bs20 = -1003, bs21 = 0, b30 = -1002, bs30 = -1003, bs31 = 0, bs32 = 0))
  local_weight_posterior(posterior)
  models <- list(A1 ~ 1, A2 ~ 1, A3 ~ 1)
  fit <- bayesweight(models, dat, n.chains = 1, parallel = FALSE)
  expect_equal(as.vector(fit$weights_visit), exp(-(1:3)), tolerance = 1e-12)
  censored_fit <- bayesweight_cen(models, list(), dat, n.chains = 1, parallel = FALSE)
  expect_equal(censored_fit$weights_visit, fit$weights_visit)
})
