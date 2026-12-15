# Supply known posterior draws while exercising the public weighting functions.
predictive_weight_oracle <- function(probabilities) {
  Reduce(`+`, lapply(probabilities, `[[`, "numerator")) /
    Reduce(`+`, lapply(probabilities, `[[`, "denominator"))
}

local_weight_posterior <- function(posterior, capture_data = NULL,
                                   .env = parent.frame()) {
  fake_jags <- function(data, parameters.to.save, ...) {
    stopifnot(all(parameters.to.save %in% colnames(posterior)))
    if (!is.null(capture_data)) capture_data(data)
    structure(list(BUGSoutput = list(
      sims.array = array(posterior, dim = c(nrow(posterior), 1, ncol(posterior)),
                         dimnames = list(NULL, NULL, colnames(posterior))),
      n.chains = 1, n.burnin = 0, n.thin = 1, n.iter = nrow(posterior)
    )), class = "rjags")
  }

  testthat::local_mocked_bindings(
    jags = fake_jags,
    geweke.diag = function(...) list(list(z = 0)),
    .package = "bayesmsm", .env = .env
  )
}
