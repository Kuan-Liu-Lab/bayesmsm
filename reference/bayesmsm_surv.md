# Bayesian Marginal Structural Model for Discrete-Time Survival Outcomes

This function performs Bayesian non-parametric bootstrap to estimate the
causal effect of a treatment strategy on the cumulative risk of a first
event by a specified time horizon, using a weighted pooled logistic
regression marginal structural model fitted to person-period data.

## Usage

``` r
bayesmsm_surv(
  ymodel,
  data,
  id,
  time,
  weights = NULL,
  reference = 0,
  comparator = 1,
  horizon = NULL,
  method = "pooled_logistic",
  horizon_quantiles = c(0.25, 0.75),
  nboot = 1000,
  seed = NULL,
  parallel = TRUE,
  ncore = 4
)
```

## Arguments

- ymodel:

  Model statement for the discrete-time hazard, with the event indicator
  on the left-hand side, e.g. `event ~ factor(time) + A` or
  `event ~ factor(time) * A`.

- data:

  Data frame in person-period format (one row per unit per interval at
  risk), for example from `to_person_period`. Each unit must have
  consecutive intervals starting at 1, with follow-up ending at its
  first event. Variables not set by the strategies must be baseline
  covariates, constant within each unit.

- id:

  Character string giving the name of the unit identifier column.

- time:

  Character string giving the name of the interval index column (1, 2,
  ...).

- weights:

  Interval-specific weights, one per row: either the name of a column in
  `data` or a numeric vector of length `nrow(data)`. The weight for
  interval j is the cumulative treatment weight, multiplied by the
  cumulative censoring weight if applicable, through interval j (e.g.
  `weights_visit` from `bayesweight` or `bayesweight_cen`). The default
  is NULL, which gives every row a weight of 1.

- reference:

  Treatment strategy used as the reference for the risk difference and
  risk ratio. Either a named list with one element per treatment
  variable in `ymodel`, each of length 1 (constant over intervals) or of
  length `horizon` (one value per interval); a data frame with `horizon`
  rows and one column per treatment variable; or, if `ymodel` has a
  single variable other than `time`, a numeric value or vector of length
  `horizon`. The default is 0 (never treated).

- comparator:

  Treatment strategy used as the comparator, specified as for
  `reference`. The default is 1 (always treated).

- horizon:

  Integer time horizon J at which the cumulative risks are compared. The
  default is NULL, which uses `max(data[[time]])`. A warning is given if
  the horizon is outside the `horizon_quantiles` of the units' observed
  follow-up (the last interval each unit is observed in), where
  estimates may rest on few units or on extrapolation and the positivity
  assumption is more likely to be violated.

- method:

  Character string specifying the outcome model. The default is
  "pooled_logistic". "coxph" is reserved for a future Cox marginal
  structural model and is not yet implemented.

- horizon_quantiles:

  Numeric vector of two probabilities giving the range of observed
  follow-up times within which the horizon is expected to fall. The
  default is c(0.25, 0.75). A lower probability of 0 disables the lower
  warning; an upper probability of 1 disables the upper warning. Use
  c(0, 0.75) to check only the upper bound.

- nboot:

  Integer specifying the number of bootstrap iterations. The default is
  1000.

- seed:

  Starting seed for simulations and bootstrapping. The default is NULL.

- parallel:

  Logical scalar indicating whether to parallelize bootstrapping to
  multiple cores. The default is TRUE.

- ncore:

  Integer specifying the number of CPU cores to use in parallel
  simulation. This argument is required when parallel is set to TRUE,
  and the default is 4.

## Value

A list containing: `RD_mean`, `RR_mean`, the means of the bootstrap
estimates of the risk difference and risk ratio at the horizon; `RD_sd`,
`RR_sd`, their standard deviations; `RD_quantile`, `RR_quantile`, their
95\\ estimates with columns `effect_reference` and `effect_comparator`
(cumulative risks at the horizon under each strategy), `RD` and `RR`;
`risk_curve`, a list with matrices `reference` and `comparator` of the
bootstrap cumulative risks at each interval up to the horizon (one row
per iteration); `coefficients`, a matrix of the pooled logistic
coefficients in each iteration; `reference` and `comparator`, the
strategies; `horizon`; and `method`.

## Details

The outcome model is a discrete-time hazard model, \$\$logit\\h_j(\bar
a)\\ = \alpha_j + g\_\beta(\bar a_j, j),\$\$ where \\h_j(\bar a) =
P(T^{\bar a} = j \mid T^{\bar a} \ge j)\\. Each row of `data` is one
interval j during which a unit was event-free at the start and
uncensored, with outcome 1 if the first event occurred during that
interval and 0 otherwise. A unit whose first event occurs in interval 3
contributes rows 0, 0, 1.

In each bootstrap iteration, every unit receives one Bayesian bootstrap
weight drawn from a Dirichlet(1, ..., 1) distribution. This weight is
shared across all of the unit's rows and multiplied by the row's
interval-specific treatment (and censoring) weight, and the pooled
logistic model is refitted. The hazards under each strategy are then
predicted for intervals 1 to `horizon`, and the cumulative risk is
calculated as \\R\_{\bar a}(J) = 1 - \prod\_{j=1}^{J}\\1 - h_j(\bar
a)\\\\, assuming no competing events. The risk difference and risk ratio
at the horizon are calculated within each iteration. If the outcome
model includes baseline covariates, the risks are standardized over
their distribution in each iteration. Standardization represents units
present in `data`; units with no observed person-period rows are not
represented. For strategy variables with at most ten distinct observed
values, a separate warning identifies strategy values absent from an
interval's risk set.

The exponentiated treatment coefficient is an interval event odds ratio,
not a hazard ratio. Raw model coefficients are stored in `coefficients`;
the reported causal contrasts are risk differences and risk ratios.

Using only current treatment in `ymodel` assumes that earlier treatment
has no additional effect on the current counterfactual hazard. A
treatment-by-time interaction does not relax that treatment-history
assumption. For carryover, create lagged or cumulative treatment columns
and include them in `ymodel`. Set every treatment-history column
coherently in both strategy lists; the function does not derive lagged
or cumulative columns from a strategy's `A`. For example, with no
treatment before baseline and horizon 3, never treated is
`list(A = 0, lagA = c(0, 0, 0))` and always treated is
`list(A = 1, lagA = c(0, 1, 1))`.

Treatment must precede the outcome it is used to predict. The supplied
simulation and reshaping conventions order covariates, treatment,
censoring, and event ascertainment within each interval. If treatment is
decided after the event assessment at a visit, align the previous
treatment with the current event and align the assignment weights and
confounders to that treatment time.

## Examples

``` r
# 1) Simulate a small discrete-time survival data set over 3 visits
amodel <- list(
  c("(Intercept)" = 0, "L1_1" = 0.5, "L2_1" = -0.5),
  c("(Intercept)" = 0, "L1_2" = 0.5, "L2_2" = -0.5, "A_prev" = 0.3),
  c("(Intercept)" = 0, "L1_3" = 0.5, "L2_3" = -0.5, "A_prev" = 0.3))
ymodel <- list(
  c("(Intercept)" = -2, "L1_1" = 0.5, "A" = -0.5),
  c("(Intercept)" = -2, "L1_2" = 0.5, "A" = -0.5),
  c("(Intercept)" = -2, "L1_3" = 0.5, "A" = -0.5))
testdata <- simData(n = 200, n_visits = 3, covariate_counts = c(2, 2, 2),
                    amodel = amodel, ymodel = ymodel, y_type = "survival",
                    seed = 123)
# 2) Reshape to person-period format (unit weights for illustration)
longdata <- to_person_period(testdata,
                             event = c("Y1", "Y2", "Y3"),
                             treatment = c("A1", "A2", "A3"),
                             weights = matrix(1, nrow(testdata), 3))
# 3) Fit the weighted pooled logistic MSM and compare always vs never treated at visit 3
model <- bayesmsm_surv(ymodel = event ~ factor(time) + A,
                       data = longdata,
                       id = "id",
                       time = "time",
                       weights = "weights",
                       reference = 0,
                       comparator = 1,
                       horizon = 3,
                       nboot = 10,
                       seed = 890123,
                       parallel = FALSE)
summary_bayesmsm(model)
#>                  mean         sd       2.5%       97.5%
#> Reference   0.2757661 0.05538832  0.2065127  0.35890467
#> Comparator  0.1839365 0.03499027  0.1362029  0.24114809
#> RD         -0.0918296 0.04546827 -0.1675256 -0.04653101
#> RR          0.6774227 0.11459853  0.5243670  0.79803398
```
