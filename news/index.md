# Changelog

## bayesmsm 1.1.0

- Add
  [`bayesmsm_surv()`](https://kuan-liu-lab.github.io/bayesmsm/reference/bayesmsm_surv.md)
  for discrete-time survival marginal structural models fitted by
  weighted pooled logistic regression. It reports cumulative risks, risk
  differences, and risk ratios at a specified horizon, bootstrap risk
  curves, and model coefficients. `method = "coxph"` is reserved for a
  future implementation and currently gives an explicit error.
- Return cumulative posterior mean weights through each visit as
  `weights_visit` from
  [`bayesweight()`](https://kuan-liu-lab.github.io/bayesmsm/reference/bayesweight.md)
  and
  [`bayesweight_cen()`](https://kuan-liu-lab.github.io/bayesmsm/reference/bayesweight_cen.md),
  alongside the existing `weights`.
- Add
  [`to_person_period()`](https://kuan-liu-lab.github.io/bayesmsm/reference/to_person_period.md)
  to attach interval weights and end follow-up at the first event,
  censoring, or unobserved interval.
- Support monotone post-event missingness in
  [`bayesweight()`](https://kuan-liu-lab.github.io/bayesmsm/reference/bayesweight.md)
  and include RR in
  [`plot_est_box()`](https://kuan-liu-lab.github.io/bayesmsm/reference/plot_est_box.md)
  when the output has no OR column.
- Add `simData(y_type = "survival")`, survival regression tests, and a
  vignette whose example code is not evaluated during package builds.
- Warn about horizons outside the specified follow-up quantiles and
  unsupported treatment strategies. The default remains
  `horizon_quantiles = c(0.25, 0.75)`; use `c(0, 0.75)` to check only
  the upper follow-up bound.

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
