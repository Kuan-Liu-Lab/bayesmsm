# Changelog

## bayesmsm 1.0.1

- Install JAGS 5 before R dependencies in the GitHub Pages workflow,
  verify the linked JAGS runtime, and run the package tests before
  building the site. Document JAGS as a system dependency and explain
  the current installation requirements.

- Correct serial bootstrap sampling so each draw uses its own Dirichlet
  weights and reproduces the parallel results for the same seed.

- Calculate treatment weights from the probability of the treatment
  received and censoring weights from the probability of remaining
  uncensored. Align the marginal censoring covariates with JAGS and
  preserve subject histories when preparing shuffled, monotonically
  censored data for JAGS.

- Include the intercept and total exposure in cumulative treatment
  effects, and report binary average potential outcomes on the
  probability scale.

- Preserve subject alignment in
  [`simData()`](https://kuan-liu-lab.github.io/bayesmsm/reference/simData.md)
  with right censoring, including continuous outcomes. These fixes
  change numerical results with censoring.

- Fix intercept-only treatment models, summaries of cumulative binary
  models, and data frame or numeric vector input to
  [`plot_ATE()`](https://kuan-liu-lab.github.io/bayesmsm/reference/plot_ATE.md).

- Correct examples, return-value documentation, vignettes, and the
  README. Clarify that weighting formulas require additive numeric
  columns, with transformations and interactions prepared in the data
  beforehand.

## bayesmsm 1.0.0

CRAN release: 2025-06-17

- Initial CRAN submission.
