test_that("treatment weights use the probability of each observed treatment", {
  dat <- data.frame(
    A1 = c(0, 1, 0, 1, 1, 0), L1 = c(-1, 0.2, 0.8, -0.4, 1.2, 0.5),
    A2 = c(1, 0, 0, 1, 0, 1), L2 = c(0.3, -0.7, 1, 0.5, -0.2, -1.1)
  )
  posterior <- rbind(
    c(b10 = -0.4, b11 = 0.8, bs10 = 0.2, b20 = 0.1, b21 = -0.7,
      b22 = 0.3, bs20 = -0.3, bs21 = 0.4),
    c(b10 = 0.1, b11 = 0.5, bs10 = -0.1, b20 = -0.2, b21 = -0.4,
      b22 = 0.6, bs20 = 0.2, bs21 = 0.1)
  )
  prepared <- NULL
  local_weight_posterior(posterior, function(x) prepared <<- x)

  result <- bayesweight(
    list(A1 ~ L1, A2 ~ L2 + A1), dat, n.chains = 1,
    n.iter = 2, n.burnin = 0, n.thin = 1, parallel = FALSE
  )
  probabilities <- function(draws) lapply(seq_len(nrow(draws)), function(j) {
    b <- draws[j, ]
    numerator <- dbinom(dat$A1, 1, plogis(b["bs10"])) *
      dbinom(dat$A2, 1, plogis(b["bs20"] + b["bs21"] * dat$A1))
    denominator <- dbinom(dat$A1, 1, plogis(b["b10"] + b["b11"] * dat$L1)) *
      dbinom(dat$A2, 1, plogis(b["b20"] + b["b21"] * dat$L2 + b["b22"] * dat$A1))
    list(numerator = numerator, denominator = denominator)
  })

  expected_weights <- function(draws) predictive_weight_oracle(probabilities(draws))
  expect_equal(result$weights, expected_weights(posterior), tolerance = 1e-12)
  old_weights <- rowMeans(vapply(probabilities(posterior), function(p) {
    p$numerator / p$denominator
  }, numeric(nrow(dat))))
  expect_gt(max(abs(result$weights - old_weights)), 1e-4)
  first_visit <- lapply(seq_len(nrow(posterior)), function(j) {
    b <- posterior[j, ]
    list(numerator = dbinom(dat$A1, 1, plogis(b["bs10"])),
         denominator = dbinom(dat$A1, 1, plogis(b["b10"] + b["b11"] * dat$L1)))
  })
  expect_equal(as.vector(result$weights_visit[, 1]), predictive_weight_oracle(first_visit), tolerance = 1e-12)
  expect_equal(as.vector(result$weights_visit[, 2]), result$weights, tolerance = 1e-12)

  # Independently sampled real JAGS coefficients must give the same predictive ratio.
  con <- textConnection(result$model_string)
  on.exit(close(con), add = TRUE)
  jags_model <- rjags::jags.model(
    con, data = prepared, n.chains = 1, n.adapt = 1000, quiet = TRUE,
    inits = list(.RNG.name = "base::Wichmann-Hill", .RNG.seed = 74201)
  )
  sampled <- as.matrix(rjags::coda.samples(
    jags_model, variable.names = colnames(posterior), n.iter = 2
  ))
  local_weight_posterior(sampled)
  recalculated <- bayesweight(list(A1 ~ L1, A2 ~ L2 + A1), dat,
                              n.chains = 1, parallel = FALSE)
  expect_equal(recalculated$weights, expected_weights(sampled), tolerance = 1e-10)
})

test_that("both weighting functions handle intercept-only treatment models", {
  dat <- data.frame(A1 = c(0, 1, 1, 0))
  posterior <- rbind(c(b10 = -0.4, bs10 = 0.2), c(b10 = 0.1, bs10 = -0.1))
  local_weight_posterior(posterior)
  expected <- predictive_weight_oracle(lapply(seq_len(nrow(posterior)), function(j) {
    list(numerator = dbinom(dat$A1, 1, plogis(posterior[j, "bs10"])),
         denominator = dbinom(dat$A1, 1, plogis(posterior[j, "b10"])))
  }))

  result <- bayesweight(list(A1 ~ 1), dat, n.chains = 1, parallel = FALSE)
  expect_equal(result$weights, expected, tolerance = 1e-12)
  result_cen <- bayesweight_cen(list(A1 ~ 1), list(), dat,
                                n.chains = 1, parallel = FALSE)
  expect_equal(result_cen$weights, expected, tolerance = 1e-12)
  expect_equal(dim(result$weights_visit), c(nrow(dat), 1L))
  expect_equal(as.vector(result$weights_visit[, 1]), expected, tolerance = 1e-12)
  expect_equal(result_cen$weights_visit, result$weights_visit, tolerance = 1e-12)
})

test_that("censoring weights preserve histories and use survival probabilities", {
  # Early-censored rows are interspersed with subjects observed at both visits.
  dat <- data.frame(
    A1 = c(0, 1, 1, 0, 1, 0), L1 = c(-0.9, 0.3, 1.2, -0.4, 0.7, -1.1),
    C1 = c(1, 0, 0, 1, 0, 0), A2 = c(NA, 0, 1, NA, 1, 0),
    L2 = c(NA, 0.5, -0.2, NA, 1.1, -0.6), C2 = c(NA, 1, 0, NA, 0, 0)
  )
  posterior <- rbind(
    c(b10 = -0.4, b11 = 0.8, bs10 = 0.2, b20 = 0.1, b21 = -0.7,
      b22 = 0.3, bs20 = -0.3, bs21 = 0.4,
      s10 = -1, s11 = 0.2, s12 = 0.5, ts10 = -0.8,
      s20 = -0.6, s21 = -0.3, s22 = 0.4, ts20 = -0.5, ts21 = 0.7),
    c(b10 = 0.1, b11 = 0.5, bs10 = -0.1, b20 = -0.2, b21 = -0.4,
      b22 = 0.6, bs20 = 0.2, bs21 = 0.1,
      s10 = -0.7, s11 = 0.4, s12 = 0.2, ts10 = -1.1,
      s20 = -0.9, s21 = 0.1, s22 = 0.6, ts20 = -0.2, ts21 = 0.3)
  )
  prepared <- NULL
  local_weight_posterior(posterior, function(x) prepared <<- x)
  result <- bayesweight_cen(
    list(A1 ~ L1, A2 ~ L2 + A1), list(C1 ~ L1 + A1, C2 ~ L2 + A2), dat,
    n.chains = 1, parallel = FALSE
  )

  # JAGS indexes every earlier visit by the same subject as the later visit.
  expect_equal(prepared$N1, 6)
  expect_equal(prepared$N2, 4)
  expect_equal(prepared$A1, dat$A1[c(2, 3, 5, 6, 1, 4)])
  expect_equal(prepared$A1s, prepared$A1)
  expect_equal(prepared$L1[1:4], dat$L1[c(2, 3, 5, 6)])
  expect_equal(prepared$C1[1:4], rep(0, 4))
  expect_equal(prepared$A2, dat$A2[c(2, 3, 5, 6)])
  expect_equal(prepared$A2s, prepared$A2)
  expect_equal(prepared$L2, dat$L2[c(2, 3, 5, 6)])
  expect_equal(prepared$C2, dat$C2[c(2, 3, 5, 6)])

  expected <- lapply(seq_len(nrow(posterior)), function(j) {
    b <- posterior[j, ]
    numerator <- dbinom(dat$A1, 1, plogis(b["bs10"])) *
      dbinom(dat$A2, 1, plogis(b["bs20"] + b["bs21"] * dat$A1)) *
      dbinom(0, 1, plogis(b["ts10"])) *
      dbinom(0, 1, plogis(b["ts20"] + b["ts21"] * dat$A1))
    denominator <- dbinom(dat$A1, 1, plogis(b["b10"] + b["b11"] * dat$L1)) *
      dbinom(dat$A2, 1, plogis(b["b20"] + b["b21"] * dat$L2 + b["b22"] * dat$A1)) *
      dbinom(0, 1, plogis(b["s10"] + b["s11"] * dat$L1 + b["s12"] * dat$A1)) *
      dbinom(0, 1, plogis(b["s20"] + b["s21"] * dat$L2 + b["s22"] * dat$A2))
    list(numerator = numerator, denominator = denominator)
  })

  expect_equal(result$weights, predictive_weight_oracle(expected), tolerance = 1e-12)
  expect_equal(which(is.na(result$weights)), c(1L, 4L))
  first_visit <- lapply(seq_len(nrow(posterior)), function(j) {
    b <- posterior[j, ]
    list(numerator = dbinom(dat$A1, 1, plogis(b["bs10"])) * dbinom(0, 1, plogis(b["ts10"])),
         denominator = dbinom(dat$A1, 1, plogis(b["b10"] + b["b11"] * dat$L1)) *
           dbinom(0, 1, plogis(b["s10"] + b["s11"] * dat$L1 + b["s12"] * dat$A1)))
  })
  expect_equal(as.vector(result$weights_visit[, 1]), predictive_weight_oracle(first_visit), tolerance = 1e-12)
  expect_equal(as.vector(result$weights_visit[, 2]), result$weights, tolerance = 1e-12)
})

test_that("late-starting censoring models condition on earlier treatments", {
  dat <- data.frame(A1 = c(0, 1, 0, 1), A2 = c(1, 0, 0, 1), C2 = c(0, 1, 0, 0))
  posterior <- rbind(
    c(b10 = -0.4, bs10 = 0.2, b20 = 0.1, b21 = 0.3, bs20 = -0.3, bs21 = 0.4,
      s20 = -0.6, ts20 = -0.5, ts21 = 0.7),
    c(b10 = 0.1, bs10 = -0.1, b20 = -0.2, b21 = 0.6, bs20 = 0.2, bs21 = 0.1,
      s20 = -0.9, ts20 = -0.2, ts21 = 0.3)
  )
  local_weight_posterior(posterior)
  result <- bayesweight_cen(
    list(A1 ~ 1, A2 ~ A1), list(C2 ~ 1), dat, n.chains = 1, parallel = FALSE
  )
  expected <- lapply(seq_len(nrow(posterior)), function(j) {
    b <- posterior[j, ]
    numerator <- dbinom(dat$A1, 1, plogis(b["bs10"])) *
      dbinom(dat$A2, 1, plogis(b["bs20"] + b["bs21"] * dat$A1)) *
      dbinom(0, 1, plogis(b["ts20"] + b["ts21"] * dat$A1))
    denominator <- dbinom(dat$A1, 1, plogis(b["b10"])) *
      dbinom(dat$A2, 1, plogis(b["b20"] + b["b21"] * dat$A1)) *
      dbinom(0, 1, plogis(b["s20"]))
    list(numerator = numerator, denominator = denominator)
  })

  expect_equal(result$weights, predictive_weight_oracle(expected), tolerance = 1e-12)
})

test_that("intermittent missing model variables cannot shift JAGS subject histories", {
  dat <- data.frame(A1 = c(0, 1, 0), A2 = c(1, NA, 0),
                     L1 = c(0.1, 0.2, 0.3), L2 = c(NA, NA, 0.4),
                     C1 = c(0, 0, 0), C2 = c(0, NA, 0))
  trt <- list(A1 ~ L1, A2 ~ L2 + A1)
  cen <- list(C1 ~ L1, C2 ~ L2 + A2)
  expect_error(bayesweight(trt, dat, n.chains = 1, parallel = FALSE), "predictors must be observed")
  expect_error(bayesweight_cen(trt, cen, dat, n.chains = 1, parallel = FALSE),
               "variables must be observed")
  dat$L2[1] <- 0.5
  dat$C2[1] <- NA
  expect_error(bayesweight_cen(trt, cen, dat, n.chains = 1, parallel = FALSE),
               "variables must be observed")
})
