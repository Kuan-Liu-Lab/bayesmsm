# Changelog

## bayesmsm 1.1.1

- Correct both weighting functions to use the ratio of posterior mean
  cumulative numerator and denominator probabilities (Saarela et al.,
  2015, Equation 8), rather than the posterior mean of draw-specific
  ratios. This changes weights and estimates for survival and
  end-of-study outcomes. Calculate probabilities in log space to avoid
  underflow for rare histories.
- Add optional per-visit `event` columns to
  [`bayesweight()`](https://kuan-liu-lab.github.io/bayesmsm/reference/bayesweight.md)
  and
  [`bayesweight_cen()`](https://kuan-liu-lab.github.io/bayesmsm/reference/bayesweight_cen.md).
  Exclude units after their first event or censoring before fitting the
  assignment models, regardless of post-follow-up zeros or NAs. Return
  the fitted `risk_set` matrix and preserve subject alignment for shared
  predictors and later-visit variables.
- Document within-interval treatment timing and the assumptions made by
  current-treatment-only outcome models. Add consistent lagged and
  cumulative treatment strategies to the survival vignette.
- Add optional `lmodel` to
  [`simData()`](https://kuan-liu-lab.github.io/bayesmsm/reference/simData.md)
  for Gaussian covariates depending on past treatment and covariates.
  Add carryover and treatment-confounder feedback simulation scenarios
  and regression checks without expensive CRAN examples.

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
