# Summary function to generate result table from bayesmsm

This function generates a ready to use result table that contents the
estimated APO and ATE and their 95% credible intervals

## Usage

``` r
summary_bayesmsm(model)
```

## Arguments

- model:

  A model object from bayesmsm

## Value

A summary table of the results from bayesmsm.

## Examples

``` r
# 1) Specify simple treatment-assignment models
amodel <- list(
  c("(Intercept)" =  0, "L1_1" =  0.5, "L2_1" = -0.5),
  c("(Intercept)" =  0, "L1_2" =  0.5, "L2_2" = -0.5, "A_prev" = 0.3)
)
# 2) Specify a binary-outcome model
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
  y_type           = "binary",
  right_censor     = FALSE,
  seed             = 123)
model <- bayesmsm(ymodel = Y ~ A1 + A2,
                  nvisit = 2,
                  reference = c(rep(0,2)),
                  comparator = c(rep(1,2)),
                  treatment_effect_type = "sq",
                  family = "binomial",
                  data = testdata,
                  wmean = rep(1,200),
                  nboot = 10,
                  optim_method = "BFGS",
                  seed = 890123,
                  parallel = FALSE)
summary_bayesmsm(model)
#>                  mean         sd        2.5%     97.5%
#> Reference  0.45119238 0.10008220  0.32962559 0.6198315
#> Comparator 0.53919315 0.04724062  0.48412180 0.6271616
#> RD         0.08800077 0.13313464 -0.09297543 0.2857657
#> RR         1.26187942 0.36440493  0.85192912 1.8364653
#> OR         1.64271143 0.92235184  0.68377933 3.2555027
```
