# Overview

## bayesmsm

*bayesmsm* is an R package that implements the Bayesian marginal
structural models to estimate average treatment effect for drawing
causal inference with time-varying treatment assignment and confounding
with extension to handle informative right-censoring. The Bayesian
marginal structural models are semi-parametric and feature a two-step
estimation process. The first step involves Bayesian parametric
estimation of the time-varying treatment assignment models and the
second step involves non-parametric Bayesian bootstrap to estimate the
average treatment effect between two distinct treatment sequences of
interest.

Reference paper on Bayesian marginal structural models:

- Saarela, O., Stephens, D. A., Moodie, E. E., & Klein, M. B. (2015). On
  Bayesian estimation of marginal structural models. Biometrics, 71(2),
  279-288.

- Liu, K., Saarela, O., Feldman, B. M., & Pullenayegum, E. (2020).
  Estimation of causal effects with repeatedly measured outcomes in a
  Bayesian framework. Statistical Methods in Medical Research, 29(9),
  2507-2519.

# Installation

Install [JAGS 5](https://sourceforge.net/projects/mcmc-jags/files/)
before installing the R package. Current versions of `rjags` and
`R2jags` require JAGS 5. On Windows, choose the JAGS installer matching
your R version; the Rtools45 build supports R 4.5 and R 4.6.

``` r

install.packages("bayesmsm")
library(bayesmsm)
```

# Dependency

JAGS is an external system dependency, installed separately from the R
packages.

This package depends on the following R packages:

- `MCMCpack`
- `doParallel`
- `foreach`
- `parallel`
- `R2jags`
- `coda`
- `ggplot2`

# Quick Start

Here are some examples demonstrating how to use the `bayesmsm` package:

``` r

# Simulate binary outcome data without right-censoring
testdata <- simData(
  n = 200,
  n_visits = 2,
  covariate_counts = c(2, 2),
  amodel = list(
    c("(Intercept)" = -0.3, "L1_1" = 0.4, "L2_1" = -0.2),
    c("(Intercept)" = -0.1, "L1_2" = 0.3, "L2_2" = -0.1, "A_prev" = 0.5)
  ),
  ymodel = c("(Intercept)" = -0.8, "A1" = 0.2, "A2" = 0.4,
             "L1_2" = 0.3, "L2_2" = -0.3),
  y_type = "binary",
  right_censor = FALSE,
  seed = 123
)

# Calculate Bayesian weights
weights <- bayesweight(
  trtmodel.list = list(
    A1 ~ L1_1 + L2_1,
    A2 ~ L1_2 + L2_2 + A1
  ),
  data = testdata,
  n.chains = 1,
  n.iter = 25000,
  n.burnin = 15000,
  n.thin = 5,
  seed = 890123,
  parallel = FALSE
)

# Perform Bayesian non-parametric bootstrap
model <- bayesmsm(
  ymodel = Y ~ A1 + A2,
  nvisit = 2,
  reference = c(0, 0),
  comparator = c(1, 1),
  treatment_effect_type = "sq",
  family = "binomial",
  data = testdata,
  wmean = weights$weights,
  nboot = 1000,
  optim_method = "BFGS",
  seed = 890123,
  parallel = TRUE,
  ncore = 2
)

# View model summary
summary_bayesmsm(model)
```

## Discrete-time survival outcomes

[`bayesmsm_surv()`](https://kuan-liu-lab.github.io/bayesmsm/reference/bayesmsm_surv.md)
fits a weighted pooled logistic survival model and reports cumulative
risks, RD, and RR at `horizon`. `weights_visit` supplies cumulative
weights for each interval, and
[`to_person_period()`](https://kuan-liu-lab.github.io/bayesmsm/reference/to_person_period.md)
ends follow-up at the first event or censoring. For example, with
randomized treatment and unit weights:

``` r

survdata <- simData(
  n = 200, n_visits = 2,
  amodel = list(c("(Intercept)" = 0), c("(Intercept)" = 0)),
  ymodel = list(c("(Intercept)" = -2, "A" = -0.5),
                c("(Intercept)" = -2, "A" = -0.5)),
  y_type = "survival", seed = 123
)
longdata <- to_person_period(survdata, event = c("Y1", "Y2"),
                             treatment = c("A1", "A2"))
survmodel <- bayesmsm_surv(
  event ~ factor(time) + A, data = longdata, id = "id", time = "time",
  reference = 0, comparator = 1, horizon = 2,
  nboot = 100, seed = 123, parallel = FALSE
)
summary_bayesmsm(survmodel)
```

For observational data and informative censoring, use the
interval-specific weights demonstrated in
[`vignette("bayesmsm-survival", package = "bayesmsm")`](https://kuan-liu-lab.github.io/bayesmsm/articles/bayesmsm-survival.md).
Supply `event = c("Y1", "Y2")` to the weighting function as well as to
[`to_person_period()`](https://kuan-liu-lab.github.io/bayesmsm/reference/to_person_period.md)
so that both stages exclude post-event observations. Weights use the
ratio of posterior-predictive cumulative probabilities. The example
assumes treatment precedes the interval’s event assessment and has no
carryover beyond current treatment. The vignette shows lagged and
cumulative treatment strategies and treatment-confounder feedback
simulation. The default horizon warning uses follow-up quantiles
`c(0.25, 0.75)`; set `horizon_quantiles = c(0, 0.75)` to check only the
upper follow-up bound. `method = "coxph"` is reserved and currently
reports “not yet implemented”.

# License

This package is licensed under the MIT License. See the LICENSE file for
details.

# Citation

Please cite our software using:

``` R
@Manual{,
  title = {bayesmsm: Fitting Bayesian Marginal Structural Models for Longitudinal Observational Data},
  author = {Kuan Liu and Xiao Yan and Martin Urner},
  year = {2026},
  note = {R package version 1.1.1},
  url = {https://kuan-liu-lab.github.io/bayesmsm/},
}
```

# Contact

- e-mail: <kuan.liu@utoronto.ca>, <Clarence.YXA@gmail.com>
- Please report bugs by opening an
  [issue](https://github.com/Kuan-Liu-Lab/bayesmsm/issues/new).
