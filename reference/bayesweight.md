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
  parallel = TRUE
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
  unit. Measurements after a first event may be \`NA\`; follow-up must
  be monotone.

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

## Value

A list containing \`weights\`, the posterior mean cumulative weights
through the last visit; \`weights_visit\`, a matrix with one row per
unit and one column per visit, containing posterior means of cumulative
weights through that visit; and \`model_string\`, the generated JAGS
model. The last column of \`weights_visit\` equals \`weights\`.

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
#>    Total graph size: 5250
#> 
#> Initializing model
#> 
#> Warning: Some parameters have not converged with Geweke index > 1.96. More iterations may be needed.
summary(weights$weights)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.2873  0.6034  0.8333  1.0535  1.1923  6.1768 
```
