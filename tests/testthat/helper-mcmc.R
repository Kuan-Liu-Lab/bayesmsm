# These short smoke runs test the interface, not MCMC convergence. Leave every
# unexpected warning visible, including warnings from JAGS itself.
with_short_mcmc <- function(expr) {
  withCallingHandlers(expr, warning = function(w) {
    if (identical(conditionMessage(w), paste0(
      "Some parameters have not converged with Geweke index > 1.96. ",
      "More iterations may be needed."
    ))) invokeRestart("muffleWarning")
  })
}
