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

## Treatment timing and the risk set

An interval in these examples has the ordering

``` math
L_j \longrightarrow A_j \longrightarrow C_j \longrightarrow Y_j.
```

Covariates are measured before treatment; treatment is assigned before
the interval’s event is assessed. At interval j, the assignment models
include only people without an earlier event or censoring. An event in j
ends follow-up after j. Censoring in j is modeled using the treatment
and covariates in j, but that interval contributes no outcome row
because its event status was not ascertained. Pass the event columns to
the weighting function, not just to the reshaping function. Post-event
values coded as zero must not re-enter the assignment models.

If a clinic assesses event status at visit j and only then decides
treatment, the treatment for the event interval ending at j is the
previous treatment. Reindex the data so the exposure and its
pre-treatment confounders precede the outcome; align the cumulative
weights to those treatment decisions as well. Changing only the outcome
formula to a lagged exposure does not correct weights computed for a
different exposure interval.

Saarela et al. (2015), Section 6, illustrate pooled logistic survival
analysis with visit-specific cumulative weights and follow-up ending at
the first event. Their application lags laboratory covariates to
maintain temporal order. That example is a useful guide to aligning
recorded visits with exposure intervals.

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
  event = paste0("Y", 1:5),
  n.chains = 1,
  n.iter = 2000,
  n.burnin = 1000,
  n.thin = 5,
  seed = 890123,
  parallel = FALSE)

round(head(weights_surv$weights_visit), 3)
colSums(weights_surv$risk_set)
```

    #>      visit1 visit2 visit3 visit4 visit5
    #> [1,]  0.781  0.641  0.529  0.445  0.249
    #> [2,]  1.426     NA     NA     NA     NA
    #> [3,]  0.795     NA     NA     NA     NA
    #> [4,]  1.059  0.622     NA     NA     NA
    #> [5,]  0.529  0.327     NA     NA     NA
    #> [6,]  1.046  0.863  0.681     NA     NA
    #> visit1 visit2 visit3 visit4 visit5
    #>   1000    809    659    551    453

- `weights_visit` has one row per person and one column per visit.
  Column j is the ratio of the posterior mean cumulative numerator
  probability to the posterior mean cumulative denominator probability
  through interval j. Treatment and remaining-uncensored probabilities
  are included inside each cumulative product. This is the weight for
  that person’s row for interval j. It is `NA` after follow-up ends.
- `bayesweight` returns `weights_visit` in the same way when there is no
  censoring.
- `risk_set` records which people were used in the treatment and
  censoring models at each visit. An event or censoring in j excludes
  the person after j;
  [`to_person_period()`](https://kuan-liu-lab.github.io/bayesmsm/reference/to_person_period.md)
  also excludes the current censored interval from the outcome analysis.

Writing $`N_{ij}^{(s)}`$ and $`D_{ij}^{(s)}`$ for the cumulative
numerator and denominator probabilities in draw s, the estimator is

``` math
\widehat{SW}_{ij} =
\frac{S^{-1}\sum_s N_{ij}^{(s)}}{S^{-1}\sum_s D_{ij}^{(s)}}.
```

This follows the posterior-predictive ratio in Saarela et al. (2015),
Equation 8, and Zou et al. (2026), Equation 10. It differs from
averaging $`N_{ij}^{(s)}/D_{ij}^{(s)}`$. The change also applies to
end-of-study outcomes.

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
    #> 1  1    1     0 1 0.7814088
    #> 2  1    2     0 1 0.6406306
    #> 3  1    3     0 1 0.5293518
    #> 4  1    4     0 0 0.4448741
    #> 5  1    5     0 0 0.2485822
    #> 6  4    1     0 0 1.0587024
    #> 7  4    2     1 0 0.6218815
    #> 8  5    1     0 1 0.5285901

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
    #> Reference   0.3191681 0.05019998  0.2236714 0.420414631
    #> Comparator  0.2037444 0.02760899  0.1518948 0.261821273
    #> RD         -0.1154238 0.06021608 -0.2277046 0.005209715
    #> RR          0.6569815 0.15316589  0.4269097 1.020282037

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

The simple model `event ~ factor(time) + A` assumes no additional effect
of earlier treatment on the current counterfactual hazard after
specifying current treatment. Allowing `factor(time) * A` lets that
current-treatment effect vary with time; it does not relax the
treatment-history assumption. When carryover is plausible, include
lagged or cumulative treatment. Keogh et al. (2023), Section 4.2.1,
discuss current-treatment, treatment-duration, and treatment-history
MSMs.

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

## Carryover and cumulative treatment histories

Here `lagA` is the treatment in the previous interval and `cumA` is the
number of earlier treated intervals. We assume no treatment before the
first interval. The histories are formed separately for each person and
never cross person boundaries.

``` r

longdat <- longdat[order(longdat$id, longdat$time), ]
longdat$lagA <- ave(longdat$A, longdat$id,
                     FUN = function(a) c(0, head(a, -1)))
longdat$cumA <- ave(longdat$A, longdat$id,
                     FUN = function(a) cumsum(a) - a)

model_carryover <- bayesmsm_surv(
  event ~ factor(time) + A + lagA,
  data = longdat, id = "id", time = "time", weights = "weights",
  reference = list(A = 0, lagA = c(0, 0, 0, 0)),
  comparator = list(A = 1, lagA = c(0, 1, 1, 1)),
  horizon = 4, nboot = 500, seed = 74201, parallel = FALSE)
```

Always treated has `lagA = 0, 1, 1, 1`, because the first interval has
no earlier treatment. The reference has zero in both columns throughout.
A model using `cumA` instead would use
`reference = list(A = 0, cumA = 0)` and
`comparator = list(A = 1, cumA = 0:3)` at horizon 4. For a changing
treatment strategy, derive its own lags and cumulative counts from that
same strategy.
[`bayesmsm_surv()`](https://kuan-liu-lab.github.io/bayesmsm/reference/bayesmsm_surv.md)
does not update these derived columns automatically.

An exact two-visit regression example included with the package has a
first interval risk of 0.10 for everyone. The second-interval risk is
0.35 after an untreated first interval and 0.15 after a treated first
interval, independently of current treatment. The true
sustained-treatment RD is $`0.9(0.15 - 0.35) = -0.18`$. A model
containing current and lagged treatment recovers -0.18; the
current-treatment-only model returns zero in this balanced example.
Correct weights do not compensate for omitting the needed history.

## Simulating treatment-confounder feedback

The optional `lmodel` argument makes later confounders depend on earlier
treatment. In the following example,
$`L_{1,2} = 0.8 A_1 + 0.4 L_{1,1} + \epsilon_2`$ with standard normal
innovations. That confounder affects both the next treatment and the
next event. The second event hazard also contains `A_prev`, introducing
treatment carryover.

``` r

feedback_data <- simData(
  n = 1000, n_visits = 2, covariate_counts = c(1, 1),
  lmodel = list(NULL, list(c("A_prev" = 0.8, "L1_1" = 0.4))),
  amodel = list(c("(Intercept)" = 0, "L1_1" = 0.6),
                c("(Intercept)" = 0, "L1_2" = 0.6, "A_prev" = 0.4)),
  ymodel = list(c("(Intercept)" = -2, "L1_1" = 0.4, "A" = -0.3),
                c("(Intercept)" = -2, "L1_2" = 0.4, "A" = -0.3, "A_prev" = -0.7)),
  y_type = "survival", seed = 715)
feedback_weights <- bayesweight(
  list(A1 ~ L1_1, A2 ~ L1_2 + A1), data = feedback_data,
  event = c("Y1", "Y2"), n.chains = 1,
  n.iter = 2000, n.burnin = 1000, n.thin = 5,
  seed = 74201, parallel = FALSE)
feedback_long <- to_person_period(
  feedback_data, event = c("Y1", "Y2"), treatment = c("A1", "A2"),
  weights = feedback_weights$weights_visit)
feedback_long$lagA <- ifelse(feedback_long$time == 1, 0,
                             feedback_data$A1[feedback_long$id])
feedback_fit <- bayesmsm_surv(
  event ~ factor(time) * A + lagA + A:lagA,
  data = feedback_long, id = "id", time = "time", weights = "weights",
  reference = list(A = 0, lagA = c(0, 0)),
  comparator = list(A = 1, lagA = c(0, 1)),
  horizon = 2, nboot = 500, seed = 74201, parallel = FALSE)
summary_bayesmsm(feedback_fit)
```

    #>                  mean         sd       2.5%       97.5%
    #> Reference   0.2778075 0.03122743  0.2221246  0.34501726
    #> Comparator  0.1696174 0.01902245  0.1364473  0.20939538
    #> RD         -0.1081902 0.03557552 -0.1837742 -0.03897165
    #> RR          0.6178840 0.09678484  0.4503956  0.83824502

The second example uses a saturated treatment-history model for two
intervals: two possible treatments in interval 1 and four possible
histories in interval 2. This avoids assuming that marginalizing the
conditional simulation model leaves a simple common logistic treatment
effect. The evolving confounder belongs in the treatment model;
adjusting for it as if it were an unaffected baseline covariate would
change the causal question.

A separate maintainer validation used 30 data sets of 2,000 people per
scenario. The posterior-predictive weights used two independent worker
chains with 4,000 iterations each (2,000 burn-in; thinning 5). The table
reports weighted point estimates, with the Dirichlet weights at their
mean; MCSE is the standard error of the mean RD across the 30 simulated
data sets.

| Scenario and analysis | True RD | Mean RD | MCSE |
|----|---:|---:|---:|
| Carryover, current treatment only, known assignment weights | -0.1800 | -0.0072 | 0.0041 |
| Carryover, treatment history, known assignment weights | -0.1800 | -0.1875 | 0.0057 |
| Feedback, treatment history, no weights | -0.0768 | -0.0391 | 0.0035 |
| Feedback, current treatment only, known assignment weights | -0.0768 | -0.0481 | 0.0037 |
| Feedback, treatment history, known assignment weights | -0.0768 | -0.0819 | 0.0041 |
| Feedback, treatment history, posterior-predictive weights | -0.0768 | -0.0822 | 0.0040 |

The two correctly specified weighted history analyses have mean errors
within about 1.4 Monte Carlo standard errors of the corresponding
truths. The reproducible maintainer scripts are in `dev/` in the source
repository and are excluded from package builds; these simulation runs
add no CRAN build time.

## Assumptions

- No competing events: the cumulative risk is $`1 - \prod_j (1 - h_j)`$.
- Sequential exchangeability for treatment and for censoring given the
  variables in the treatment and censoring models, positivity, and
  consistency.
- A correctly specified marginal structural model for the hazard,
  including the relevant treatment history. Time interactions alone do
  not account for carryover.
- Correct temporal alignment of pre-treatment confounders, treatment,
  censoring, and event ascertainment; explicit event-free risk sets in
  the assignment models.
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
- Keogh, R. H., Gran, J. M., Seaman, S. R., Davies, G., &
  Vansteelandt, S. (2023). Causal inference in survival analysis using
  longitudinal observational data: Sequential trials and marginal
  structural models. Statistics in Medicine, 42, 2191–2225.
  <https://doi.org/10.1002/sim.9718>
- Zou, Y., Hu, L., Ricciuto, A., Deneau, M., & Liu, K. (2026). Bayesian
  sensitivity analysis for causal estimation with time-varying
  unmeasured confounding. Statistics in Medicine, 45, e70481.
  <https://doi.org/10.1002/sim.70481>
