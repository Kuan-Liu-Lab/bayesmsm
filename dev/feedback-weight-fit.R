# Used by validate-survival-methods.R in a fresh R process for each replicate.
# Isolating repeated fits avoids accumulating external JAGS model state.
# Prototype multi-chain fits in one JAGS process terminated in native code on
# Windows; their partial results are excluded. Use the public worker API below.
fit_feedback_weights <- function(data, seed) {
  library(bayesmsm)
  # Exercise the supported API: one JAGS chain in each independent worker.
  # The parallel public interface does not export chain diagnostics.
  weights <- bayesweight(list(A1 ~ L1_1, A2 ~ L1_2 + A1), data,
                          event = c("Y1", "Y2"), n.chains = 2,
                          n.iter = 4000, n.burnin = 2000, n.thin = 5,
                          seed = seed, parallel = TRUE)
  list(weights = weights, Rhat = NA_real_)
}
