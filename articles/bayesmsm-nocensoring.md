# \`bayesmsm\` for longitudinal data without right-censoring

## Introduction

- The `bayesmsm` package enables easy implementation of the Bayesian
  marginal structural models (BMSMs) for longitudinal data. The
  methodology of BMSMs can be divided into 2 estimation steps:

  - Step 1. Bayesian treatment effect weight estimation
  - Step 2. Bayesian non-parametric bootstrap to maximize the utility
    function with respect to the causal effect

- For Step 1, we estimate treatment weights $`w_{ij}`$ using posterior
  samples of the $`\alpha`$ and $`\beta`$ via fitting a series of
  logistic regressions in a Bayesian framework. The package is able to
  handle longitudinal data without and with right-censoring. For Step 2,
  $`P_n(v_{ij})`$ is estimated via non-parametric Bayesian bootstrap
  with $`Dir(1,...,1)`$ sampling weights.

- The main functions in this package include:

  - `bayesweight`: Calculates Bayesian weights for subject-specific
    treatment effects.
  - `bayesweight_cen`: Calculates Bayesian weights for subject-specific
    treatment effects with right-censored data.
  - `bayesmsm`: Estimates marginal structural models using the
    calculated Bayesian weights.
  - `plot_ATE`: Plots the estimated Average Treatment Effect (ATE).
  - `plot_APO`: Plots the estimated Average Potential Outcome (APO).
  - `plot_est_box`: Plots the distribution of estimated treatment
    effects.
  - `summary_bayesmsm`: Summarizes the model results from `bayesmsm`.
  - `simData`: Generates synthetic longitudinal data with optional
    right-censoring

- Installation

  - To install the bayesmsm package, you can use the `devtools` package
    to install it directly from GitHub.

## Simulated longitudinal observational data without right-censoring

In this vignette, we demonstrate how to simulate a clean longitudinal
dataset without censoring using
[`simData()`](https://kuan-liu-lab.github.io/bayesmsm/reference/simData.md).
We generate data for **100** individuals observed over **2** visits. At
each visit, two normally distributed covariates (`L1_j`, `L2_j`) and a
binary treatment assignment (`A_j`) are created. No censoring is
applied, so all covariates, treatments, and the final outcome *Y* are
fully observed. The outcome *Y* is binary, generated from a logistic
model on the covariate and treatment history.

| Variable       | Description                             |
|----------------|-----------------------------------------|
| `L1_1`, `L2_1` | Baseline covariates (continuous)        |
| `L1_2`, `L2_2` | Time-varying covariates at visit 2      |
| `A1`, `A2`     | Binary treatments at visits 1 and 2     |
| `Y`            | Binary end-of-study outcome (1 = event) |

``` r

# 1) Define coefficient lists for 2 visits
amodel <- list(
  # Visit 1: logit P(A1=1) = -0.3 + 0.4*L1_1 - 0.2*L2_1
  c("(Intercept)" = -0.3, "L1_1" = 0.4, "L2_1" = -0.2),
  # Visit 2: logit P(A2=1) = -0.1 + 0.3*L1_2 - 0.1*L2_2 + 0.5*A_prev
  c("(Intercept)" = -0.1, "L1_2" = 0.3, "L2_2" = -0.1, "A_prev" = 0.5)
)

# 2) Define binary outcome model: logistic on treatments and last covariates
ymodel <- c(
  "(Intercept)" = -0.8,
  "A1"          = 0.2,
  "A2"          = 0.4,
  "L1_2"        = 0.3,
  "L2_2"        = -0.3
)

# 3) Load package and simulate data without censoring
simdat <- simData(
  n                = 100,
  n_visits         = 2,
  covariate_counts = c(2, 2),
  amodel           = amodel,
  ymodel           = ymodel,
  y_type           = "binary",
  right_censor     = FALSE,
  seed             = 123
)

# 4) Inspect first rows
head(simdat)
#>          L1_1        L2_1 A1        L1_2       L2_2 A2 Y
#> 1 -0.56047565 -0.71040656  1 -0.37560287  1.0149432  0 0
#> 2 -0.23017749  0.25688371  0 -0.56187636 -1.9927485  1 0
#> 3  1.55870831 -0.24669188  0 -0.34391723 -0.4272793  1 0
#> 4  0.07050839 -0.34754260  1  0.09049665  0.1166373  1 1
#> 5  0.12928774 -0.95161857  0  1.59850877 -0.8932076  0 1
#> 6  1.71506499 -0.04502772  1 -0.08856511  0.3339029  1 0
```

- Suppose the causal parameter of interest is the average treatment
  effect between always treated and never treated,

``` math
ATE = E(Y^{(1,1)}) - E(Y^{(0,0)})
```

## Bayesian treatment effect weight estimation using `bayesweight`

- The following code calls the function `bayesweight` to run JAGS and
  calculate the weights.
  - Non-parallel computing requires that `n.chains = 1`. Parallel MCMC
    requires at least 2 chains because computing is running on 1 core
    per chain, and we recommend using at most 2 chains less than the
    number of available cores on your computer.
  - The function returns the JAGS model as `model_string`, which the
    user can inspect to review the model specifications.
- Parameters Description:
  - `trtmodel.list`: A list of formulas in temporal order with the
    time-specific treatment variable on the left hand side and additive
    numeric pre-treatment covariates on the right hand side. Create
    transformed or interaction columns in the data before specifying
    these formulas.
  - `data`: The dataset containing all the variables specified in
    trtmodel.list.
  - `n.chains`: Number of MCMC chains to run. For non-parallel
    execution, this should be set to 1. For parallel execution, it
    requires at least 2 chains.
  - `n.iter`: Total number of iterations for each chain (including
    burn-in).
  - `n.burnin`: Number of iterations to discard at the beginning of the
    simulation (burn-in).
  - `n.thin`: Thinning rate for the MCMC sampler.
  - `seed`: Seed to ensure reproducibility.
  - `parallel`: Logical flag indicating whether to run the MCMC chains
    in parallel. Default is TRUE.

``` r

weights <- bayesweight(
  trtmodel.list = list(
    A1 ~ L1_1 + L2_1,
    A2 ~ L1_2 + L2_2 + A1),
  data = simdat,
  n.chains = 1,
  n.iter = 200,
  n.burnin = 100,
  n.thin = 1,
  seed = 890123,
  parallel = FALSE)
#> Compiling model graph
#>    Resolving undeclared variables
#>    Allocating nodes
#> Graph information:
#>    Fully observed stochastic nodes: 400
#>    Unobserved stochastic nodes: 10
#>    Total graph size: 2650
#> 
#> Initializing model

summary(weights$weights)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.6742  0.8760  0.9951  1.0925  1.2299  2.3874
```

- It returns a list containing:
  - `weights`: The calculated weights for subject-specific treatment
    effects, computed by taking the average of the weights across all
    MCMC iterations.
  - `model_string`: A character of the JAGS model based on input of the
    argument trtmodel.list.
- We can print and view the JAGS model stored in `model_string` from the
  above function output:

``` r

cat(weights$model_string)
#> model{
#> #N = nobs
#> for(i in 1:N){
#> 
#> # visit 1;
#> # marginal treatment assignment model, visit 1;
#> A1s[i] ~ dbern(pA1s[i])
#> pA1s[i] <- ilogit(bs10)
#> 
#> # conditional treatment assignment model, visit 1;
#> A1[i] ~ dbern(pA1[i])
#> pA1[i] <- ilogit(b10 + b11*L1_1[i] + b12*L2_1[i])
#> 
#> # visit 2;
#> # marginal treatment assignment model, visit 2;
#> A2s[i] ~ dbern(pA2s[i])
#> pA2s[i] <- ilogit(bs20 + bs21*A1s[i])
#> 
#> # conditional treatment assignment model, visit 2;
#> A2[i] ~ dbern(pA2[i])
#> pA2[i] <- ilogit(b20 + b21*L1_2[i] + b22*L2_2[i] + b23*A1[i])
#> 
#> # export quantity in full posterior specification;
#> w[i] <- ((pA1s[i] * A1s[i] + (1 - pA1s[i]) * (1 - A1s[i]))*(pA2s[i] * A2s[i] + (1 - pA2s[i]) * (1 - A2s[i])))/((pA1[i] * A1[i] + (1 - pA1[i]) * (1 - A1[i]))*(pA2[i] * A2[i] + (1 - pA2[i]) * (1 - A2[i])))
#> }
#> 
#> #prior;
#> bs10~dnorm(0,.01)
#> b10~dnorm(0,.01)
#> b11~dnorm(0,.01)
#> b12~dnorm(0,.01)
#> bs20~dnorm(0,.01)
#> bs21~dnorm(0,.01)
#> b20~dnorm(0,.01)
#> b21~dnorm(0,.01)
#> b22~dnorm(0,.01)
#> b23~dnorm(0,.01)
#> }
```

## Bayesian non-parametric bootstrap to maximize the utility function with respect to the causal effect using `bayesmsm`

The function `bayesmsm` estimates causal effect of time-varying
treatments. It uses subject-specific treatment assignment weights
*weights* calculated using `bayesweight`, and performs Bayesian
non-parametric bootstrap to estimate the causal parameters.

- Parameters Description:
  - `ymodel`: A formula representing the marginal outcome model using
    treatment variables or a cumulative treatment column.
  - `nvisit`: Specifies the number of visits or time points considered
    in the model.
  - `reference`: The baseline or reference intervention across all
    visits, typically represented by a vector of zeros indicating no
    treatment (default is a vector of all zeros).
  - `comparator`: The comparison intervention across all visits,
    typically represented by a vector of ones indicating full treatment
    (default is a vector of all ones).
  - `treatment_effect_type`: A character string specifying the type of
    treatment effect to estimate. Options are “sq” for sequential
    treatment effects, which estimates effects for specific treatment
    sequences across visits, and “cum” for cumulative treatment effects,
    which assumes a single cumulative treatment variable representing
    the total exposure. The default is “sq”.
  - `family`: Specifies the outcome distribution family; use “gaussian”
    for continuous outcomes or “binomial” for binary outcomes (default
    is “gaussian”).
  - `data`: The dataset containing all variables required for the model.
  - `wmean`: A vector of treatment assignment weights. Default is a
    vector of ones, implying equal weighting.
  - `nboot`: The number of bootstrap iterations to perform for
    estimating the uncertainty around the causal estimates.
  - `optim_method`: The optimization method used to find the best
    parameters in the model (default is ‘BFGS’).
  - `seed`: A seed value to ensure reproducibility of results.
  - `parallel`: A logical flag indicating whether to perform
    computations in parallel (default is TRUE).
  - `ncore`: The number of cores to use for parallel computation
    (default is 4).

``` r

model <- bayesmsm(ymodel = Y ~ A1 + A2,
  nvisit = 2,
  reference = c(rep(0,2)),
  comparator = c(rep(1,2)),
  family = "binomial",
  data = simdat,
  wmean = weights$weights,
  nboot = 50,
  optim_method = "BFGS",
  parallel = TRUE,
  seed = 890123,
  ncore = 2)
str(model)
#> List of 12
#>  $ RD_mean    : num 0.0961
#>  $ RR_mean    : num 1.57
#>  $ OR_mean    : num 1.95
#>  $ RD_sd      : num 0.121
#>  $ RR_sd      : num 0.673
#>  $ OR_sd      : num 1.14
#>  $ RD_quantile: Named num [1:2] -0.163 0.291
#>   ..- attr(*, "names")= chr [1:2] "2.5%" "97.5%"
#>  $ RR_quantile: Named num [1:2] 0.599 2.912
#>   ..- attr(*, "names")= chr [1:2] "2.5%" "97.5%"
#>  $ OR_quantile: Named num [1:2] 0.476 4.487
#>   ..- attr(*, "names")= chr [1:2] "2.5%" "97.5%"
#>  $ bootdata   :'data.frame': 50 obs. of  5 variables:
#>   ..$ effect_reference : num [1:50] 0.262 0.371 0.276 0.42 0.278 ...
#>   ..$ effect_comparator: num [1:50] 0.267 0.287 0.312 0.235 0.457 ...
#>   ..$ RD               : num [1:50] 0.00502 -0.08425 0.03588 -0.18578 0.17921 ...
#>   ..$ RR               : num [1:50] 1.019 0.773 1.13 0.558 1.644 ...
#>   ..$ OR               : num [1:50] 1.026 0.682 1.189 0.423 2.187 ...
#>  $ reference  : num [1:2] 0 0
#>  $ comparator : num [1:2] 1 1
```

- It returns a model object which contains:
  - `RD_mean`, `RR_mean`, `OR_mean`: posterior means of the risk
    difference, risk ratio, and odds ratio for always treated versus
    never treated. Corresponding `*_sd` and `*_quantile` components give
    standard deviations and 95% credible intervals. For this binary
    outcome, the risk difference is a difference in outcome
    probabilities, the risk ratio compares those probabilities, and the
    odds ratio compares their odds. These are estimates from the
    simulated sample; their numerical values depend on the fitted
    weights and bootstrap draws.
  - `bootdata`: a data frame containing bootstrap average potential
    outcomes for the reference and comparator on the probability scale,
    together with RD, RR, and OR.
  - `reference`, `comparator`: the reference level and comparator level
    the user chooses to compare. Here the reference level is never
    treated (0,0), and the comparator level is always treated (1,1).
- Summary function to generate result table from `bayesmsm`
  - The `summary_bayesmsm` function automatically generates a summary
    table of the model output from the function `bayesmsm`.

``` r

summary_bayesmsm(model)
#>                 mean         sd       2.5%     97.5%
#> Reference  0.2374917 0.07215232  0.1181805 0.3835011
#> Comparator 0.3336388 0.08153640  0.1978979 0.4772249
#> RD         0.0961471 0.12064559 -0.1630280 0.2914770
#> RR         1.5669357 0.67261869  0.5994545 2.9118558
#> OR         1.9491487 1.13771140  0.4758013 4.4870181
```

## Visualization functions: `plot_ATE`, `plot_APO`, `plot_est_box`

The `bayesmsm` package also provides several other functions for
visualizing the above results: `plot_ATE`, `plot_APO`, and
`plot_est_box`. These functions help the user better interpret the
estimated causal effects.

- Plotting the Average Treatment Effect (ATE)
  - The `plot_ATE` function generates a plot of the estimated ATE with
    its 95% credible interval.

``` r

plot_ATE(model)
```

![](bayesmsm-nocensoring_files/figure-html/unnamed-chunk-8-1.png)

- Plotting the Average Potential Outcome (APO)
  - Similarly, the `plot_APO` function plots the estimated APO for both
    the reference and comparator level effects.

``` r

plot_APO(model, "effect_reference")
```

![](bayesmsm-nocensoring_files/figure-html/unnamed-chunk-9-1.png)

``` r

plot_APO(model, "effect_comparator")
```

![](bayesmsm-nocensoring_files/figure-html/unnamed-chunk-9-2.png)

- Plotting the Distribution of Estimated Treatment Effects
  - The `plot_est_box` function generates an error bar plot of the
    estimated treatment effects (APO and ATE) from the bootstrap
    samples.

``` r

plot_est_box(model)
```

![](bayesmsm-nocensoring_files/figure-html/unnamed-chunk-10-1.png)

## Reference

- Saarela, O., Stephens, D. A., Moodie, E. E. M., & Klein, M. B. (2015).
  On Bayesian estimation of marginal structural models. Biometrics,
  71(2), 279–288. <https://doi.org/10.1111/biom.12269>
- Robins, J. M., Hernán, M. A., & Brumback, B. (2000). Marginal
  structural models and causal inference in epidemiology. Epidemiology,
  11(5), 550–560. <https://doi.org/10.1097/00001648-200009000-00011>
- Liu, K., Saarela, O., Feldman, B. M., & Pullenayegum, E. (2020).
  Estimation of causal effects with repeatedly measured outcomes in a
  Bayesian framework. Statistical Methods in Medical Research, 29(9),
  2507–2519. <https://doi.org/10.1177/0962280219900362>
