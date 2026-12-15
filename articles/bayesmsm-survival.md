# \`bayesmsm\` for discrete-time survival outcomes

## Introduction

- This vignette shows how to use `bayesmsm` when the outcome is the time
  to a first event measured in discrete intervals (visits), for example
  a first positive test at one of several study visits.

- Following Hernán’s formulation, the data are arranged in person-period
  format: one row per person per interval during which the person was
  event-free at the start and still under follow-up. The binary outcome
  for each row is whether the first event occurred during that interval.
  Someone whose first event occurs in interval 3 contributes the
  outcomes 0, 0, 1, and their follow-up ends there. These rows encode
  the survival likelihood $`(1-h_1)(1-h_2)h_3`$. Loss to follow-up
  before the event is ascertained is censoring.

- For a treatment strategy $`\bar a`$, the marginal structural model for
  the discrete-time hazard is a weighted pooled logistic regression,

``` math
\operatorname{logit}\{h_j(\bar a)\} = \alpha_j + g_\beta(\bar a_j, j),
\qquad
h_j(\bar a) = P(T^{\bar a} = j \mid T^{\bar a} \ge j),
```

where $`\alpha_j`$ captures the baseline hazard over follow-up and
$`g_\beta`$ specifies how the treatment history available at the start
of the interval relates to that interval’s hazard (e.g. $`\beta a_j`$,
with a treatment-by-time interaction if warranted).

- The causal estimands are the **risk difference** and **risk ratio at a
  chosen time horizon** $`J`$. The hazards under each strategy are
  predicted and converted to cumulative risks,

``` math
R_{\bar a}(J) = 1 - \prod_{j=1}^{J}\{1 - h_j(\bar a)\},
```

assuming no competing events. The exponentiated logistic coefficient is
an interval event odds ratio. This interface reports cumulative-risk
contrasts and does not report that coefficient as a hazard ratio or as
the treatment effect.

- The estimation follows the same two steps as the rest of the package:

  - Step 1. Bayesian treatment (and censoring) weight estimation with
    `bayesweight` or `bayesweight_cen`, which now also return
    `weights_visit`, the cumulative weight through each visit.
  - Step 2. Bayesian non-parametric bootstrap with `bayesmsm_surv`. In
    each bootstrap iteration, every person receives one $`Dir(1,...,1)`$
    weight, shared across all of their rows and multiplied by their
    interval-specific weights. The pooled logistic model is refitted,
    the hazards are predicted under each strategy, and the cumulative
    risks, risk difference and risk ratio are calculated within the
    iteration.

- The new functions in this update are:

  - `bayesmsm_surv`: Estimates the weighted pooled logistic marginal
    structural model and the risk difference and risk ratio at the time
    horizon. A `method` argument is included so that a Cox marginal
    structural model (`method = "coxph"`) can be added in a later
    version.
  - `to_person_period`: Converts wide data (one row per person) to
    person-period format.
  - `simData(y_type = "survival")`: Generates discrete-time survival
    outcomes.

## Simulated longitudinal data with a discrete-time survival outcome

We simulate **1000** individuals over **5** visits. At each visit, two
normally distributed covariates (`L1_j`, `L2_j`) and a binary treatment
(`Aj`) are generated, then a right-censoring indicator (`Cj`), and then,
for people still under follow-up, an indicator `Yj` of whether the first
event occurred during the interval. Once an individual is censored or
has the event, all later values are set to `NA`.

| Variable       | Description                                              |
|----------------|----------------------------------------------------------|
| `L1_j`, `L2_j` | Covariates at visit j (continuous)                       |
| `Aj`           | Binary treatment at visit j                              |
| `Cj`           | Censoring indicator: 1 = lost to follow-up in interval j |
| `Yj`           | First event during interval j (1 = event)                |

``` r

library(bayesmsm)

# 1) Treatment models: logit P(Aj = 1) on covariates at visit j and the previous treatment
amodel <- list(
  c("(Intercept)" = 0, "L1_1" = 0.8, "L2_1" = -0.8),
  c("(Intercept)" = 0, "L1_2" = 0.8, "L2_2" = -0.8, "A_prev" = 0.5),
  c("(Intercept)" = 0, "L1_3" = 0.8, "L2_3" = -0.8, "A_prev" = 0.5),
  c("(Intercept)" = 0, "L1_4" = 0.8, "L2_4" = -0.8, "A_prev" = 0.5),
  c("(Intercept)" = 0, "L1_5" = 0.8, "L2_5" = -0.8, "A_prev" = 0.5))

# 2) Discrete-time hazard models: logit P(Yj = 1 | at risk) on L1_j and current treatment A
ymodel <- list(
  c("(Intercept)" = -2.5, "L1_1" = 0.8, "A" = -0.7),
  c("(Intercept)" = -2.5, "L1_2" = 0.8, "A" = -0.7),
  c("(Intercept)" = -2.5, "L1_3" = 0.8, "A" = -0.7),
  c("(Intercept)" = -2.5, "L1_4" = 0.8, "A" = -0.7),
  c("(Intercept)" = -2.5, "L1_5" = 0.8, "A" = -0.7))

# 3) Censoring models: logit P(Cj = 1) on L1_j and current treatment A
cmodel <- list(
  c("(Intercept)" = -2.5, "L1_1" = 0.8, "A" = 0.5),
  c("(Intercept)" = -2.5, "L1_2" = 0.8, "A" = 0.5),
  c("(Intercept)" = -2.5, "L1_3" = 0.8, "A" = 0.5),
  c("(Intercept)" = -2.5, "L1_4" = 0.8, "A" = 0.5),
  c("(Intercept)" = -2.5, "L1_5" = 0.8, "A" = 0.5))

simdat_surv <- simData(
  n                = 1000,
  n_visits         = 5,
  covariate_counts = rep(2, 5),
  amodel           = amodel,
  ymodel           = ymodel,
  y_type           = "survival",
  right_censor     = TRUE,
  cmodel           = cmodel,
  seed             = 123)

head(simdat_surv[, c("L1_1", "A1", "C1", "Y1", "A2", "C2", "Y2")])
```

    #>          L1_1 A1 C1 Y1 A2 C2 Y2
    #> 1 -0.56047565  1  0  0  1  0  0
    #> 2 -0.23017749  0  1 NA NA NA NA
    #> 3  1.55870831  1  1 NA NA NA NA
    #> 4  0.07050839  0  0  0  0  0  1
    #> 5  0.12928774  1  0  0  0  0  1
    #> 6  1.71506499  1  0  0  1  0  0

In this simulation, the true cumulative risk by visit 4 is 0.329 under
never treated and 0.189 under always treated, so the true risk
difference is -0.140 and the true risk ratio is 0.575.

## Step 1. Interval-specific treatment and censoring weights using `bayesweight_cen`

The treatment and censoring models are specified exactly as for an
end-of-study outcome. At visit j, the models are fitted among people
still under follow-up, that is, event-free and uncensored at the start
of the interval. The censoring model at visit j is for loss to follow-up
during interval j, before the event is ascertained.

``` r

weights_surv <- bayesweight_cen(
  trtmodel.list = list(
    A1 ~ L1_1 + L2_1,
    A2 ~ L1_2 + L2_2 + A1,
    A3 ~ L1_3 + L2_3 + A2,
    A4 ~ L1_4 + L2_4 + A3,
    A5 ~ L1_5 + L2_5 + A4),
  cenmodel.list = list(
    C1 ~ L1_1 + L2_1 + A1,
    C2 ~ L1_2 + L2_2 + A2,
    C3 ~ L1_3 + L2_3 + A3,
    C4 ~ L1_4 + L2_4 + A4,
    C5 ~ L1_5 + L2_5 + A5),
  data = simdat_surv,
  n.chains = 1,
  n.iter = 2000,
  n.burnin = 1000,
  n.thin = 5,
  seed = 890123,
  parallel = FALSE)

round(head(weights_surv$weights_visit), 3)
```

    #>      visit1 visit2 visit3 visit4 visit5
    #> [1,]  0.783  0.646  0.534  0.454  0.254
    #> [2,]  1.435     NA     NA     NA     NA
    #> [3,]  0.798     NA     NA     NA     NA
    #> [4,]  1.060  0.624     NA     NA     NA
    #> [5,]  0.530  0.329     NA     NA     NA
    #> [6,]  1.055  0.873  0.694     NA     NA

- `weights_visit` has one row per person and one column per visit.
  Column j is the posterior mean of the cumulative treatment weight
  through visit j multiplied by the cumulative censoring weight through
  interval j. This is the weight for that person’s row for interval j.
  It is `NA` after a person stops being followed.
- `bayesweight` returns `weights_visit` in the same way when there is no
  censoring.

This illustrative 2,000-iteration, single-chain run flagged some Geweke
diagnostics. Assess convergence with longer runs and multiple chains
before interpreting an analysis; the numbers here demonstrate the
interface.

## Converting to person-period data using `to_person_period`

``` r

longdat <- to_person_period(
  simdat_surv,
  event     = paste0("Y", 1:5),
  treatment = paste0("A", 1:5),
  censor    = paste0("C", 1:5),
  weights   = weights_surv$weights_visit)

head(longdat, 8)
```

    #>   id time event A   weights
    #> 1  1    1     0 1 0.7833557
    #> 2  1    2     0 1 0.6455403
    #> 3  1    3     0 1 0.5340512
    #> 4  1    4     0 0 0.4540980
    #> 5  1    5     0 0 0.2537309
    #> 6  4    1     0 0 1.0604666
    #> 7  4    2     1 0 0.6240790
    #> 8  5    1     0 1 0.5296022

Person 1 is followed through all 5 intervals without an event. Person 4
has their first event in interval 2 and contributes the outcomes 0, 1.
Persons 2 and 3 are censored in interval 1 and contribute no rows.

- Parameters Description:
  - `data`: A wide data set with one row per person.
  - `event`: The per-visit event indicators, in temporal order.
  - `treatment`: The per-visit treatment variables, stacked into one
    column `A`.
  - `censor`: The per-visit censoring indicators. A person contributes
    no rows from the interval in which they are censored.
  - `weights`: A matrix of interval-specific weights, one column per
    visit, such as `weights_visit`.
  - `id`, `baseline`: Optional identifier column and baseline covariates
    to copy to each row.

## Step 2. Bayesian non-parametric bootstrap using `bayesmsm_surv`

- Parameters Description:
  - `ymodel`: The discrete-time hazard model,
    e.g. `event ~ factor(time) + A`. `factor(time)` gives one intercept
    $`\alpha_j`$ per interval. A treatment-by-time interaction,
    `event ~ factor(time) * A`, lets the treatment effect on the hazard
    vary over follow-up.
  - `data`: The person-period data.
  - `id`, `time`: The names of the person identifier and interval index
    columns.
  - `weights`: The interval-specific weights, as a column name or a
    vector with one value per row.
  - `reference`, `comparator`: The two treatment strategies. A single
    number means the same treatment in every interval (0 = never
    treated, 1 = always treated). A vector of length `horizon` gives one
    value per interval, and a named list or data frame can set several
    treatment variables.
  - `horizon`: The interval $`J`$ at which the cumulative risks are
    compared. A warning is given if the horizon falls outside the 25th
    to 75th percentiles of observed follow-up (`horizon_quantiles`),
    where estimates may rest on few people and the positivity assumption
    is more likely to be violated.
  - `method`: The outcome model. Only `"pooled_logistic"` is available
    in this version; `"coxph"` is reserved for a future Cox marginal
    structural model.
  - `nboot`, `seed`, `parallel`, `ncore`: As in `bayesmsm`.

``` r

model_surv <- bayesmsm_surv(
  ymodel     = event ~ factor(time) + A,
  data       = longdat,
  id         = "id",
  time       = "time",
  weights    = "weights",
  reference  = 0,
  comparator = 1,
  horizon    = 4,
  nboot      = 1000,
  seed       = 890123,
  parallel   = TRUE,
  ncore      = 2)

summary_bayesmsm(model_surv)
```

    #>                  mean         sd       2.5%      97.5%
    #> Reference   0.3191064 0.05214308  0.2192544 0.42179392
    #> Comparator  0.2048930 0.02861641  0.1518962 0.26664237
    #> RD         -0.1142134 0.06345323 -0.2311463 0.01334788
    #> RR          0.6630901 0.16409641  0.4210856 1.05889307

- `Reference` and `Comparator` are the posterior mean cumulative risks
  by visit 4 under never and always treated. `RD` and `RR` are the risk
  difference and risk ratio at the horizon. The 95% credible intervals
  contain the true values (RD = -0.140, RR = 0.575).
- The object also contains `risk_curve`, the bootstrap cumulative risks
  at every interval up to the horizon, and `coefficients`, the pooled
  logistic coefficients in each bootstrap iteration.

## Visualization

The existing plotting functions work with the output of `bayesmsm_surv`.

``` r

plot_ATE(model_surv, ATE = "RD", xlab = "Risk difference at visit 4")
plot_ATE(model_surv, ATE = "RR", xlab = "Risk ratio at visit 4")
plot_est_box(model_surv)
```

The cumulative risk curves under each strategy can be drawn from
`risk_curve`:

``` r

library(ggplot2)
curve_summary <- function(risk, strategy) {
  data.frame(time = seq_len(ncol(risk)),
             risk = colMeans(risk),
             lower = apply(risk, 2, quantile, 0.025),
             upper = apply(risk, 2, quantile, 0.975),
             strategy = strategy)
}
curves <- rbind(curve_summary(model_surv$risk_curve$reference, "Never treated"),
                curve_summary(model_surv$risk_curve$comparator, "Always treated"))
ggplot(curves, aes(x = time, y = risk, colour = strategy, fill = strategy)) +
  geom_step() +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.2, colour = NA) +
  labs(x = "Visit", y = "Cumulative risk", colour = "Strategy", fill = "Strategy") +
  theme_minimal()
```

## Other treatment strategies

A strategy can change over follow-up. For example, treatment for the
first two intervals only, compared with never treated, under a model
that lets the treatment effect vary by interval:

``` r

model_surv2 <- bayesmsm_surv(
  ymodel     = event ~ factor(time) * A,
  data       = longdat,
  id         = "id",
  time       = "time",
  weights    = "weights",
  reference  = 0,
  comparator = c(1, 1, 0, 0),
  horizon    = 4,
  nboot      = 1000,
  seed       = 890123,
  parallel   = TRUE,
  ncore      = 2)
```

If `ymodel` includes baseline covariates,
e.g. `event ~ factor(time) + A + V`, the risks under each strategy are
standardized over the distribution of `V` in each bootstrap iteration.
Strategies must then be given as a named list,
e.g. `reference = list(A = 0)`.

Baseline covariates must be constant within each person. Standardization
uses people with at least one observed person-period row in the supplied
data. For the horizon warning, the default is
`horizon_quantiles = c(0.25, 0.75)`. When most people reach the final
visit, the two quantiles can coincide; use
`horizon_quantiles = c(0, 0.75)` to check only the upper follow-up
bound.

## Assumptions

- No competing events: the cumulative risk is $`1 - \prod_j (1 - h_j)`$.
- Sequential exchangeability for treatment and for censoring given the
  variables in the treatment and censoring models, positivity, and
  consistency.
- A correctly specified marginal structural model for the hazard.
  Including `factor(time)` and checking a treatment-by-time interaction
  helps.
- Censoring is monotone: once lost to follow-up, a person does not
  return.

## Reference

- Hernán, M. A., Brumback, B., & Robins, J. M. (2000). Marginal
  structural models to estimate the causal effect of zidovudine on the
  survival of HIV-positive men. Epidemiology, 11(5), 561–570.
  <https://doi.org/10.1097/00001648-200009000-00012>
- Hernán, M. A., & Robins, J. M. (2020). Causal Inference: What If. Boca
  Raton: Chapman & Hall/CRC.
- Saarela, O., Stephens, D. A., Moodie, E. E. M., & Klein, M. B. (2015).
  On Bayesian estimation of marginal structural models. Biometrics,
  71(2), 279–288. <https://doi.org/10.1111/biom.12269>
- Liu, K., Saarela, O., Feldman, B. M., & Pullenayegum, E. (2020).
  Estimation of causal effects with repeatedly measured outcomes in a
  Bayesian framework. Statistical Methods in Medical Research, 29(9),
  2507–2519. <https://doi.org/10.1177/0962280219900362>
