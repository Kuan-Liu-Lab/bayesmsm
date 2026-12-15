# Bayesian Treatment Effect Weight Estimation Using JAGS

This function estimates Bayesian importance sampling weights for
time-varying treatment effects using specified models for each treatment
time point via JAGS

## Usage

``` r
bayesweight(
  trtmodel.list,
  data,
  n.chains = 2,
  n.iter = 25000,
  n.burnin = 15000,
  n.thin = 5,
  seed = NULL,
  parallel = TRUE,
  event = NULL
)
```

## Arguments

- trtmodel.list:

  A list of formulas corresponding to each time point with the
  time-specific treatment variable on the left hand side and
  pre-treatment covariates to be balanced on the right hand side. The
  formulas must be in temporal order, and must contain all covariates to
  be balanced at that time point. Use additive numeric covariates;
  create any transformed or interaction columns in \`data\` before
  specifying the formulas.

- data:

  A data set in the form of a data frame containing the variables in
  "trtmodel.list". This must be a wide data set with exactly one row per
  unit. Follow-up must be monotone. When \`event\` is supplied,
  post-event values may be recorded as zeros or \`NA\` and are excluded
  internally.

- n.chains:

  Integer specifying the number of MCMC chains to run. Set to 1 for
  non-parallel computation. For parallel computation, it is required to
  use at least 2 chains. The default is 2.

- n.iter:

  Integer specifying the total number of iterations for each chain
  (including burn-in). The default is 25000.

- n.burnin:

  Integer specifying the number of burn-in iterations for each chain.
  The default is 15000.

- n.thin:

  Integer specifying the thinning rate for the MCMC sampler. The default
  is 5.

- seed:

  Starting seed for the JAGS model. The default is NULL.

- parallel:

  Logical scalar indicating whether to run the MCMC chains in parallel.
  The default is TRUE.

- event:

  Optional character vector naming one first-event indicator column per
  treatment visit, in temporal order. An event in interval j excludes
  that unit from treatment models after j, even if post-event
  measurements contain zeros. Missing event status also ends subsequent
  follow-up. If NULL, eligibility is inferred only from monotone
  treatment missingness.

## Value

A list containing \`weights\`, the posterior-predictive cumulative
weights through the last visit; \`weights_visit\`, a matrix with one row
per unit and one column per visit, containing posterior-predictive
cumulative weights through that visit; and \`model_string\`, the
generated JAGS model. \`risk_set\` is a logical matrix identifying the
units used at each visit. The last column of \`weights_visit\` equals
\`weights\`; post-follow-up weights are NA.

## Details

The weight through visit j is the posterior mean cumulative numerator
probability divided by the posterior mean cumulative denominator
probability, as in Saarela et al. (2015), Equation 8. Products are
formed over visits within each draw before averaging. This is different
from averaging draw-specific weight ratios. Log probabilities are used
internally for numerical stability. For survival data the timing is
covariates, treatment, censoring (if present), then event ascertainment
within each interval. Supply \`event\` explicitly for first-event
outcomes; \`to_person_period()\` alone does not restrict weight models.

## References

Saarela, O., Stephens, D. A., Moodie, E. E. M., and Klein, M. B. (2015).
On Bayesian estimation of marginal structural models. Biometrics, 71(2),
279–288. doi:10.1111/biom.12269.

## Examples

``` r
# 1) Specify simple treatment-assignment models
amodel <- list(
  c("(Intercept)" =  0, "L1_1" =  0.5, "L2_1" = -0.5),
  c("(Intercept)" =  0, "L1_2" =  0.5, "L2_2" = -0.5, "A_prev" = 0.3)
)
# 2) Specify a continuous-outcome model
ymodel <- c("(Intercept)" = 0,
            "A1"         = 0.2,
            "A2"         = 0.3,
            "L1_2"       = 0.1,
            "L2_2"       = -0.1)
# 3) Simulate without right-censoring
testdata <- simData(
  n                = 200,
  n_visits         = 2,
  covariate_counts = c(2, 2),
  amodel           = amodel,
  ymodel           = ymodel,
  y_type           = "continuous",
  right_censor     = FALSE,
  seed             = 123)
weights <- bayesweight(trtmodel.list = list(
                       A1 ~ L1_1 + L2_1,
                       A2 ~ L1_2 + L2_2 + A1),
                       data = testdata,
                       n.chains = 1,
                       n.iter = 20,
                       n.burnin = 10,
                       n.thin = 1,
                       seed = 890123,
                       parallel = FALSE)
#> module glm loaded
#> Compiling model graph
#>    Resolving undeclared variables
#>    Allocating nodes
#> Graph information:
#>    Fully observed stochastic nodes: 800
#>    Unobserved stochastic nodes: 10
#>    Total graph size: 3222
#> 
#> Initializing model
#> 
#> Warning: Some parameters have not converged with Geweke index > 1.96. More iterations may be needed.
summary(weights$weights)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.2858  0.5870  0.8083  1.0014  1.1538  5.3857 
```
