# Generate synthetic longitudinal data with optional right-censoring

This function simulates repeated measurements of normally-distributed
covariates, binary treatments, and end-of-study or first-event outcomes
for longitudinal causal analyses. When \`right_censor = TRUE\`, a
right-censoring indicator \`Cj\` is generated at each visit: if \`Cj =
1\`, all subsequent \`L\`, \`A\`, and \`Y\` values are set to \`NA\`.
For survival outcomes, \`Yj\` indicates a first event in interval j.
Censoring occurs before event ascertainment within the interval; after
the first event, all subsequent measurements are \`NA\`. Each interval
follows the ordering covariates, treatment, censoring, then event.
\`lmodel\` can introduce effects of earlier treatment on later
confounders; \`A_prev\` in a survival \`ymodel\` introduces treatment
carryover on the event hazard.

## Usage

``` r
simData(
  n,
  n_visits,
  covariate_counts = rep(2, n_visits),
  amodel,
  ymodel,
  y_type = c("binary", "continuous", "survival"),
  right_censor = FALSE,
  cmodel = NULL,
  seed = NULL,
  lmodel = NULL
)
```

## Arguments

- n:

  Integer. Sample size.

- n_visits:

  Integer. Number of visits (including baseline as visit 1).

- covariate_counts:

  Integer vector of length \`n_visits\`. Number of covariates per visit
  (default: rep(2, n_visits)).

- amodel:

  List of length \`n_visits\`. Each element is a named numeric vector of
  coefficients for the logistic model of treatment \`Aj\` on covariates
  (and \`A_prev\` for j \> 1).

- ymodel:

  Named numeric vector. Coefficients for the end-of-study outcome model.
  If \`y_type = "binary"\`, a logistic model is used; if
  \`"continuous"\`, a linear model with Gaussian noise. For \`y_type =
  "survival"\`, supply a list with one named coefficient vector per
  visit for the logistic event hazard on visit-specific covariates,
  \`A_prev\` (after visit 1), and current treatment \`A\`.

- y_type:

  Character. One of "binary", "continuous", or "survival".

- right_censor:

  Logical. If TRUE, generates \`Cj\` using \`cmodel\` at each visit.

- cmodel:

  List of length \`n_visits\`. Named numeric vectors for logistic
  censoring models at each visit, regressing \`Cj\` on covariates and
  current \`Aj\`.

- seed:

  Integer. Optional random seed.

- lmodel:

  Optional list with one element per visit, each a list of named
  coefficient vectors for that visit's covariates. Coefficients give
  Gaussian conditional means (innovation standard deviation 1) using
  \`(Intercept)\`, previously generated wide-format columns, and
  \`A_prev\` after visit 1. For example, a visit-2 covariate can use
  \`c("A_prev" = 0.8, "L1_1" = 0.4)\` to simulate treatment-confounder
  feedback. NULL retains independent standard normal covariates and
  preserves the existing simulation behavior.

## Value

A \`data.frame\` with columns \`Lk_j\`, \`Aj\`, optional \`Cj\`, and
\`Y\`. For survival outcomes, \`Y1\`, ..., \`Yn_visits\` replace the
final \`Y\` column.
