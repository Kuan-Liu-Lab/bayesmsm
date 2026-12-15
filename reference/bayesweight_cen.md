# Bayesian Treatment Effect Weight Estimation for Censored Data

This function estimates Bayesian importance sampling weights for
treatment models and censoring models across multiple time points via
JAGS

## Usage

``` r
bayesweight_cen(
  trtmodel.list,
  cenmodel.list,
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
  time-specific treatment variable on the left-hand side and
  pre-treatment covariates to be balanced on the right-hand side. The
  formulas must be in temporal order, and must contain all covariates to
  be balanced at that time point. Use additive numeric covariates;
  create any transformed or interaction columns in \`data\` before
  specifying the formulas.

- cenmodel.list:

  A list of formulas for the censored data at each time point, with
  censoring indicators on the left-hand side and additive numeric
  covariates on the right-hand side. Use 1 for censoring and 0 for
  remaining uncensored. The formulas must be in temporal order, and must
  contain all covariates to be balanced at that time point. If fewer
  censoring models than treatment models are supplied, they correspond
  to the last visits.

- data:

  A data set in the form of a data frame containing the variables in
  "trtmodel.list" and "cenmodel.list". This must be a wide data set with
  exactly one row per unit and monotone follow-up. Censoring indicators,
  and event indicators when supplied, exclude subsequent measurements
  even if those values are recorded as zeros instead of \`NA\`.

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
  treatment visit, in temporal order. Events and missing event status
  end subsequent follow-up, even if post-event measurements contain
  zeros. Censoring indicators also end subsequent follow-up. If NULL,
  events must instead be represented by monotone treatment missingness.

## Value

A list containing \`weights\`, the posterior-predictive cumulative
treatment and censoring weights through the last visit;
\`weights_visit\`, a matrix with one row per unit and one column per
visit, containing posterior-predictive cumulative weights through that
visit; and \`model_string\`, the generated JAGS model. The last column
of \`weights_visit\` equals \`weights\`. Row order matches \`data\`;
weights after follow-up ends are \`NA\`. \`risk_set\` is a logical
matrix identifying the units used in the treatment and censoring models
at each visit.

## Details

Cumulative treatment and remaining-uncensored probabilities are
multiplied within each posterior draw. The posterior mean joint
numerator probability is then divided by the posterior mean joint
denominator probability, following the posterior-predictive weighting
construction in Saarela et al. (2015), Equation 8. The returned weight
is not the posterior mean of draw-specific ratios. Computation uses log
probabilities for numerical stability. The within-interval ordering is
covariates, treatment, censoring, then event ascertainment. A unit with
an event or censoring in interval j remains in the assignment models for
j and is excluded after j. Its censored interval is subsequently
excluded by \`to_person_period()\`. Supply \`event\` explicitly for
first-event outcomes to enforce the same event-free risk sets in both
stages.

## References

Saarela, O., Stephens, D. A., Moodie, E. E. M., and Klein, M. B. (2015).
On Bayesian estimation of marginal structural models. Biometrics, 71(2),
279–288. doi:10.1111/biom.12269.

## Examples

``` r
amodel <- list(
 c("(Intercept)" = -0.3, "L1_1" = 0.4, "L2_1" = -0.2),
 c("(Intercept)" = -0.1, "L1_2" = 0.3, "L2_2" = -0.1, "A_prev" = 0.5))
ymodel <- c(
"(Intercept)" = -0.8,
"A1"          = 0.2,
"A2"          = 0.4,
"L1_2"        = 0.3,
"L2_2"        = -0.3)
cmodel <- list(
 c("(Intercept)" = -1.5, "L1_1" = 0.2, "L2_1" = -0.2, "A" = 0.2),
 c("(Intercept)" = -1.5, "L1_2" = 0.1, "L2_2" = -0.1, "A" = 0.3))
testdata <- simData(
 n                = 50,
 n_visits         = 2,
 covariate_counts = c(2, 2),
 amodel           = amodel,
 ymodel           = ymodel,
 y_type           = "binary",
 right_censor     = TRUE,
 cmodel           = cmodel,
 seed             = 123
)
weights_cen <- bayesweight_cen(
                trtmodel.list = list(
                       A1 ~ L1_1 + L2_1,
                       A2 ~ L1_2 + L2_2 + A1),
                cenmodel.list = list(
                C1 ~ L1_1 + L2_1 + A1,
                C2 ~ L1_2 + L2_2 + A2),
                data = testdata,
                n.chains = 1,
                n.iter = 20,
                n.burnin = 10,
                n.thin = 1,
                seed = 890123,
                parallel = FALSE)
#> Compiling model graph
#>    Resolving undeclared variables
#>    Allocating nodes
#> Graph information:
#>    Fully observed stochastic nodes: 360
#>    Unobserved stochastic nodes: 21
#>    Total graph size: 1305
#> 
#> Initializing model
#> 
#> Warning: Some parameters have not converged with Geweke index > 1.96. More iterations may be needed.
summary(weights_cen$weights)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max.     NAs 
#>  0.4421  0.6419  0.7795  0.9343  1.1325  2.7590      10 
```
