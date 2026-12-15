#' Bayesian Treatment Effect Weight Estimation Using JAGS
#'
#' This function estimates Bayesian importance sampling weights for time-varying treatment effects using specified models for each treatment time point via JAGS
#'
#' @param trtmodel.list A list of formulas corresponding to each time point with the time-specific treatment variable on the left hand side and pre-treatment covariates to be balanced on the right hand side. The formulas must be in temporal order, and must contain all covariates to be balanced at that time point. Use additive numeric covariates; create any transformed or interaction columns in `data` before specifying the formulas.
#' @param data A data set in the form of a data frame containing the variables in "trtmodel.list". This must be a wide data set with exactly one row per unit. Follow-up must be monotone. When `event` is supplied, post-event values may be recorded as zeros or `NA` and are excluded internally.
#' @param n.chains Integer specifying the number of MCMC chains to run. Set to 1 for non-parallel computation. For parallel computation, it is required to use at least 2 chains. The default is 2.
#' @param n.iter Integer specifying the total number of iterations for each chain (including burn-in). The default is 25000.
#' @param n.burnin Integer specifying the number of burn-in iterations for each chain. The default is 15000.
#' @param n.thin Integer specifying the thinning rate for the MCMC sampler. The default is 5.
#' @param seed Starting seed for the JAGS model. The default is NULL.
#' @param parallel Logical scalar indicating whether to run the MCMC chains in parallel. The default is TRUE.
#' @param event Optional character vector naming one first-event indicator column per
#'   treatment visit, in temporal order. An event in interval j excludes that unit
#'   from treatment models after j, even if post-event measurements contain zeros.
#'   Missing event status also ends subsequent follow-up. If NULL, eligibility is
#'   inferred only from monotone treatment missingness.
#'
#' @details The weight through visit j is the posterior mean cumulative numerator
#'   probability divided by the posterior mean cumulative denominator probability,
#'   as in Saarela et al. (2015), Equation 8. Products are formed over visits within
#'   each draw before averaging. This is different from averaging draw-specific
#'   weight ratios. Log probabilities are used internally for numerical stability.
#'   For survival data the timing is covariates, treatment, censoring (if present),
#'   then event ascertainment within each interval. Supply `event` explicitly for
#'   first-event outcomes; `to_person_period()` alone does not restrict weight models.
#'
#' @return A list containing `weights`, the posterior-predictive cumulative weights
#'   through the last visit; `weights_visit`, a matrix with one row per unit and
#'   one column per visit, containing posterior-predictive cumulative weights
#'   through that visit; and `model_string`, the generated JAGS model.
#'   `risk_set` is a logical matrix identifying the units used at each visit.
#'   The last column of `weights_visit` equals `weights`; post-follow-up weights are NA.
#' @references Saarela, O., Stephens, D. A., Moodie, E. E. M., and Klein, M. B.
#'   (2015). On Bayesian estimation of marginal structural models.
#'   Biometrics, 71(2), 279--288. doi:10.1111/biom.12269.
#'
#' @importFrom R2jags jags
#' @importFrom coda mcmc as.mcmc geweke.diag
#' @import parallel
#' @import doParallel
#' @importFrom foreach "%dopar%"
#' @importFrom stats as.formula terms var
#'
#' @export
#'
#' @examples
#' # 1) Specify simple treatment-assignment models
#' amodel <- list(
#'   c("(Intercept)" =  0, "L1_1" =  0.5, "L2_1" = -0.5),
#'   c("(Intercept)" =  0, "L1_2" =  0.5, "L2_2" = -0.5, "A_prev" = 0.3)
#' )
#' # 2) Specify a continuous-outcome model
#' ymodel <- c("(Intercept)" = 0,
#'             "A1"         = 0.2,
#'             "A2"         = 0.3,
#'             "L1_2"       = 0.1,
#'             "L2_2"       = -0.1)
#' # 3) Simulate without right-censoring
#' testdata <- simData(
#'   n                = 200,
#'   n_visits         = 2,
#'   covariate_counts = c(2, 2),
#'   amodel           = amodel,
#'   ymodel           = ymodel,
#'   y_type           = "continuous",
#'   right_censor     = FALSE,
#'   seed             = 123)
#' weights <- bayesweight(trtmodel.list = list(
#'                        A1 ~ L1_1 + L2_1,
#'                        A2 ~ L1_2 + L2_2 + A1),
#'                        data = testdata,
#'                        n.chains = 1,
#'                        n.iter = 20,
#'                        n.burnin = 10,
#'                        n.thin = 1,
#'                        seed = 890123,
#'                        parallel = FALSE)
#' summary(weights$weights)
bayesweight <- function(trtmodel.list,
                        data,
                        n.chains = 2,
                        n.iter = 25000,
                        n.burnin = 15000,
                        n.thin = 5,
                        seed = NULL,
                        parallel = TRUE,
                        event = NULL){

  create_marginal_treatment_models <- function(trtmodel.list) {

    # Use lapply to iterate over indices
    trtmodel.list_s <- lapply(seq_along(trtmodel.list), function(index) {
      # Extract the response variable (treatment variable) from each model
      response_var <- all.vars(trtmodel.list[[index]])[1]  # assuming the response is the first variable on the LHS

      # Create the marginal model formula
      if (index == 1) {
        # The first treatment model does not depend on any previous treatments
        formula_s <- as.formula(paste(response_var, "~ 1"))
      } else {
        # Subsequent treatment models depend on all previous treatments
        previous_treatments <- sapply(seq_len(index - 1), function(j) {
          all.vars(trtmodel.list[[j]])[1]
        })
        formula_s <- as.formula(paste(response_var, "~", paste(previous_treatments, collapse = " + ")))
      }

      return(formula_s)
    })

    return(trtmodel.list_s)
  }

  # Generate trtmodel.list_s
  trtmodel.list_s <- create_marginal_treatment_models(trtmodel.list)

  extract_variables_list <- function(input) {
    # Function to extract variables from a single formula
    extract_from_formula <- function(formula) {
      # Get the terms of the formula
      formula_terms <- terms(formula)

      # Extract the response variable name (if there is one)
      response_variable <- attr(formula_terms, "response")
      response_name <- if (response_variable > 0) {
        all_vars <- all.vars(formula)
        all_vars[response_variable]
      } else {NA}

      # Extract predictor variable names
      predictor_names <- attr(formula_terms, "term.labels")

      # Return a list of response and predictor variables
      list(response = response_name, predictors = predictor_names)
    }

    # Check if input is a list of formulas
    if (is.list(input)) {
      # Apply the function to each formula in the list
      lapply(input, extract_from_formula)
    } else {
      # Input is a single formula
      extract_from_formula(input)
    }
  }

  trtmodel <- extract_variables_list(trtmodel.list)
  trtmodel_s <- extract_variables_list(trtmodel.list_s)
  trt_vars <- vapply(trtmodel, function(info) info$response, character(1))
  risk <- weight_risk_data(data, trt_vars, event)
  data <- risk$data
  has_dropout <- anyNA(data[, trt_vars, drop = FALSE])

  # Function to generate and write the JAGS model
  write_jags_model <- function(trtmodel.list) {
    # Extract variable information for each formula
    var_info <- lapply(trtmodel.list, extract_variables_list)

    # Start writing the model string
    model_string <- if (has_dropout) "model{\n" else "model{\n#N = nobs\nfor(i in 1:N){\n"

    # Process each visit
    for (v in seq_along(var_info)) {
      visit <- var_info[[v]]
      response <- visit$response
      predictors <- visit$predictors
      if (has_dropout) model_string <- paste0(model_string, "for(i in 1:N", v, "){\n")

      # Marginal treatment assignment model
      model_string <- paste0(model_string,
                             "\n# visit ", v, ";\n",
                             "# marginal treatment assignment model, visit ", v, ";\n",
                             response, "s[i] ~ dbern(p", response, "s[i])\n")

      # Build the logistic model including all previous treatments
      if (v == 1) {
        model_string <- paste0(model_string, "p", response, "s[i] <- ilogit(bs", v, "0)\n")
      } else {
        bs_terms <- paste0("bs", v, "0")
        for (j in 1:(v-1)) {
          prev_response_s <- var_info[[j]]$response
          bs_terms <- paste(bs_terms, " + bs", v, j, "*", prev_response_s, "s[i]", sep = "")
        }
        model_string <- paste0(model_string, "p", response, "s[i] <- ilogit(", bs_terms, ")\n")
      }

      # Conditional treatment assignment model
      model_string <- paste0(model_string,
                             "\n# conditional treatment assignment model, visit ", v, ";\n",
                             response, "[i] ~ dbern(p", response, "[i])\n",
                             "p", response, "[i] <- ilogit(b", v, "0")
      for (p in seq_along(predictors)) {
        model_string <- paste0(model_string, " + b", v, p, "*", predictors[p], "[i]")
      }
      model_string <- paste0(model_string, ")\n")
      if (has_dropout) model_string <- paste0(model_string, "}\n")
    }

    # Posterior-predictive integration is performed in R after sampling.
    if (!has_dropout) model_string <- paste0(model_string, "}\n")
    model_string <- paste0(model_string, "\n#prior;\n")

    # Add priors for all parameters
    for (v in seq_along(var_info)) {
      visit <- var_info[[v]]
      predictors <- visit$predictors
      num_preds <- length(predictors) + 1  # +1 for intercept

      # bs parameters
      model_string <- paste0(model_string, "bs", v, "0~dnorm(0,.01)\n")
      if (v > 1) {
        for (j in 1:(v-1)) {
          model_string <- paste0(model_string, "bs", v, j, "~dnorm(0,.01)\n")
        }
      }

      # b parameters
      for (p in 0:(num_preds - 1)) {
        model_string <- paste0(model_string, "b", v, p, "~dnorm(0,.01)\n")
      }
    }

    # Add the closing brace for the model block
    model_string <- paste(model_string, "}\n", sep="")

    return(model_string)
  }

  # extracting parameters list;
  jags_model_parameter <- function(trtmodel.list){
    all_parameters <- c()

    # Process each visit
    for (v in seq_along(trtmodel.list)) {
      var_info <- extract_variables_list(trtmodel.list[[v]])
      response <- var_info$response
      predictors <- var_info$predictors

      # Add bs parameters for marginal models
      all_parameters <- c(all_parameters, sprintf("bs%d0", v))
      if (v > 1) {
        extra_bs <- sapply(1:(v-1), function(j) sprintf("bs%d%d", v, j))
        all_parameters <- c(all_parameters, extra_bs)
      }

      # Add b parameters for conditional models
      all_parameters <- c(all_parameters, sprintf("b%d0", v))  # intercept
      for (p in seq_along(predictors)) {
        all_parameters <- c(all_parameters, sprintf("b%d%d", v, p))
      }
    }

    return(unique(all_parameters))
  }

  # Prepare data and parameters for JAGS
  prepare_jags_data <- function(data, trtmodel.list) {
    # Extract variable information from formulas
    variable_info <- lapply(trtmodel.list, extract_variables_list)
    for (v in seq_along(variable_info)) {
      if (anyNA(data[risk$risk_set[, v], variable_info[[v]]$predictors, drop = FALSE])) {
        stop("Treatment predictors must be observed in every followed interval.")
      }
    }

    # Initialize the list to pass to JAGS
    variables <- lapply(variable_info, function(info) c(info$response, info$predictors))
    jags.data <- weight_jags_variables(data, variables, risk$risk_set)
    if (!has_dropout) jags.data$N <- nrow(data)

    # Loop over each formula to add necessary variables
    for (v in seq_along(variable_info)) {
      info <- variable_info[[v]]
      response <- info$response
      predictors <- info$predictors

      # Add response and its 's' version
      values <- jags.data[[response]]
      if (has_dropout) {
        values <- values[!is.na(values)]
        if (!length(values)) stop("Each treatment visit must have at least one observed unit.")
        jags.data[[paste0("N", v)]] <- length(values)
      }
      jags.data[[response]] <- values
      jags.data[[paste0(response, "s")]] <- values

    }

    return(jags.data)
  }

  # Generate the model string
  model_str <- write_jags_model(trtmodel.list)

  # Prepare JAGS data
  jags.data <- prepare_jags_data(data, trtmodel.list)
  jags.params <- jags_model_parameter(trtmodel.list)

  # Define seed for each chain
  if(!is.null(seed)){
    set.seed(seed)
  }
  new.seed.by.chain <- sample.int(2^30, size=n.chains)

  # section running rjags;
  if (parallel == TRUE) {
    if (n.chains == 1) {
      stop("Parallel MCMC requires at least 2 chains. Computing is running on 1 core per chain.")
    }
    available_cores <- detectCores(logical = FALSE)
    if (n.chains >= available_cores) {
      stop(paste("Parallel MCMC requires 1 core per chain. You have", available_cores, "cores. We recommend using", available_cores - 2, "cores."))
    }
    # Run JAGS model in parallel
    cl <- parallel::makeCluster(n.chains)
    doParallel::registerDoParallel(cl)

    posterior <- foreach::foreach(chain_idx=1:n.chains, .packages=c('R2jags'),
                         .combine='rbind') %dopar%{

                           con <- textConnection(model_str)
                           jagsfit <- R2jags::jags(data = jags.data,
                                           parameters.to.save = jags.params,
                                           model.file = con,
                                           n.chains = 1,
                                           n.iter = n.iter,
                                           n.burnin = n.burnin,
                                           n.thin = n.thin,
                                           jags.seed = new.seed.by.chain[chain_idx])
                           close(con)

                           # Combine MCMC output from multiple chains
                           out.mcmc <- coda::as.mcmc(jagsfit)
                           return(do.call(rbind, lapply(out.mcmc, as.matrix)))

                         }

    parallel::stopCluster(cl)

  } else if (parallel == FALSE) {

    if (n.chains != 1) {
      stop("Non-parallel MCMC requires 1 chain.")
    }

    con <- textConnection(model_str)
    # Run JAGS model without parallel computing
    jagsfit <- jags(data = jags.data,
                    parameters.to.save = jags.params,
                    model.file = con,
                    n.chains = 1,
                    n.iter = n.iter,
                    n.burnin = n.burnin,
                    n.thin = n.thin,
                    jags.seed = new.seed.by.chain[1])
    close(con)

    # Extract MCMC output
    out.mcmc <- coda::as.mcmc(jagsfit)
    diagnostics <- geweke.diag(out.mcmc)

    # Check diagnostics for convergence issues
    significant_indices <- which(abs(diagnostics[[1]]$z) > 1.96)
    if (length(significant_indices) > 0) {
      warning("Some parameters have not converged with Geweke index > 1.96. More iterations may be needed.")
    }

    posterior <- as.matrix(out.mcmc[[1]])

  }


  weights_visit <- posterior_predictive_weights(
    posterior, data, trtmodel, trtmodel_s
  )
  list(weights = as.vector(weights_visit[, ncol(weights_visit)]),
       weights_visit = weights_visit, model_string = model_str,
       risk_set = risk$risk_set)
}
