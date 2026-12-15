# Run outside R CMD check; dev/ is excluded from source-package builds.
# Rscript dev/validate-survival-methods.R <output-directory> [replications] [resume]
# resume reuses saved vignette and four-chain runs and repeats the simulations.
library(bayesmsm)
stopifnot("event" %in% names(formals(bayesweight)))
repo <- normalizePath(".", winslash = "/")
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[[1]] else file.path(tempdir(), "bayesmsm-method-validation")
reps <- if (length(args) > 1) as.integer(args[[2]]) else 30L
resume <- length(args) > 2 && args[[3]] == "resume"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
out <- normalizePath(out, winslash = "/")
setwd(out)
options(repos = c(CRAN = "https://cloud.r-project.org"))
cat("VERSIONS:", R.version.string, "JAGS", as.character(rjags::jags.version()),
    "bayesmsm", as.character(packageVersion("bayesmsm")), "\n")

script <- file.path(out, "vignette-code.R")
example <- new.env(parent = globalenv())
if (resume) {
  cat("STAGE: reuse saved vignette run\n")
  for (expr in parse(script)) {
    if (is.call(expr) && identical(expr[[1]], as.name("<-")) &&
        identical(expr[[2]], as.name("weights_surv"))) break
    eval(expr, example)
  }
  vignette_results <- readRDS(file.path(out, "vignette-results.rds"))
} else {
cat("STAGE: execute all vignette examples with real JAGS\n"); flush.console()
knitr::purl(file.path(repo, "vignettes/bayesmsm-survival.Rmd"), output = script,
            documentation = 0, quiet = TRUE)
sys.source(script, envir = example)
vignette_results <- list(
  weights = round(head(example$weights_surv$weights_visit), 3),
  risk_sets = colSums(example$weights_surv$risk_set),
  long = head(example$longdat[, c("id", "time", "event", "A", "weights")], 8),
  summary = summary_bayesmsm(example$model_surv),
  feedback = summary_bayesmsm(example$feedback_fit)
)
saveRDS(vignette_results, file.path(out, "vignette-results.rds"))
capture.output(print(vignette_results), file = file.path(out, "vignette-results.txt"))
}
cat("COMPLETED: vignette examples\n"); flush.console()

# Capture four independent chains, then let the public function aggregate all
# their draws. Only the package's own JAGS binding is replaced in this test.
pooled <- NULL
diagnostics <- NULL
capture_four_chains <- function(data, parameters.to.save, model.file, ...) {
  params <- list(...)
  params$n.chains <- 4
  fit <- do.call(R2jags::jags, c(list(data = data, parameters.to.save = parameters.to.save,
                                    model.file = model.file), params))
  chains <- coda::as.mcmc(fit)
  pooled <<- as.matrix(chains)
  diagnostics <<- coda::gelman.diag(chains, multivariate = FALSE)$psrf
  posterior_fit(pooled)
}
posterior_fit <- function(draws) structure(list(BUGSoutput = list(
  sims.array = array(draws, dim = c(nrow(draws), 1, ncol(draws)),
                      dimnames = list(NULL, NULL, colnames(draws))),
  n.chains = 1, n.burnin = 0, n.thin = 1, n.iter = nrow(draws)
)), class = "rjags")
models <- list(
  trtmodel.list = lapply(seq_len(5), function(j) as.formula(paste0(
    "A", j, " ~ L1_", j, " + L2_", j, if (j > 1) paste0(" + A", j - 1) else ""))),
  cenmodel.list = lapply(seq_len(5), function(j) as.formula(paste0(
    "C", j, " ~ L1_", j, " + L2_", j, " + A", j))),
  event = paste0("Y", 1:5), n.chains = 1, n.iter = 2000,
  n.burnin = 1000, n.thin = 5, parallel = FALSE, seed = 574201
)
if (resume) {
  saved <- readRDS(file.path(out, "four-chain-posterior.rds"))
  pooled <- saved$posterior; diagnostics <- saved$diagnostics
  capture_four_chains <- function(...) posterior_fit(pooled)
}
cat("STAGE: same-draw comparison with four independent JAGS chains\n"); flush.console()
four_chain <- testthat::with_mocked_bindings(
  do.call(bayesweight_cen, c(models, list(data = example$simdat_surv))),
  jags = capture_four_chains, geweke.diag = function(...) list(list(z = 0)),
  .package = "bayesmsm"
)
saveRDS(list(posterior = pooled, diagnostics = diagnostics), file.path(out, "four-chain-posterior.rds"))
zero_data <- example$simdat_surv
zero_data[is.na(zero_data)] <- 0
post_event_zeros <- testthat::with_mocked_bindings(
  do.call(bayesweight_cen, c(models, list(data = zero_data))),
  jags = function(...) posterior_fit(pooled),
  geweke.diag = function(...) list(list(z = 0)), .package = "bayesmsm"
)
stopifnot(isTRUE(all.equal(post_event_zeros$weights_visit, four_chain$weights_visit)))

# Independent probability-scale calculation using dbinom(), not package helpers.
dat <- example$simdat_surv
s <- nrow(pooled); n <- nrow(dat)
numerator <- denominator <- matrix(1, s, n)
old_weights <- new_weights <- matrix(NA_real_, n, 5)
probability <- function(prefix, predictors, observed) {
  beta <- c(paste0(prefix, "0"), if (length(predictors)) paste0(prefix, seq_along(predictors)))
  x <- cbind(1, as.matrix(dat[, predictors, drop = FALSE]))
  eta <- tcrossprod(pooled[, beta, drop = FALSE], x)
  matrix(dbinom(rep(observed, each = s), 1, as.vector(plogis(eta))), s, n)
}
for (j in seq_len(5)) {
  previous <- if (j > 1) paste0("A", seq_len(j - 1)) else character()
  conditional <- c(paste0("L1_", j), paste0("L2_", j), if (j > 1) paste0("A", j - 1))
  numerator <- numerator * probability(paste0("bs", j), previous, dat[[paste0("A", j)]]) *
    probability(paste0("ts", j), previous, rep(0, n))
  denominator <- denominator * probability(paste0("b", j), conditional, dat[[paste0("A", j)]]) *
    probability(paste0("s", j), c(paste0("L1_", j), paste0("L2_", j), paste0("A", j)), rep(0, n))
  old_weights[, j] <- colMeans(numerator / denominator)
  new_weights[, j] <- colMeans(numerator) / colMeans(denominator)
}
stopifnot(isTRUE(all.equal(unname(four_chain$weights_visit), new_weights, tolerance = 1e-12)))
point_risks <- function(long, formula = event ~ factor(time) + A,
                        horizon = max(long$time)) {
  fit <- glm(formula, data = long, weights = weights, family = quasibinomial())
  risk <- function(a) {
    nd <- data.frame(time = seq_len(horizon), A = a,
                      lagA = c(0, rep(a, horizon - 1)))
    1 - prod(1 - predict(fit, nd, type = "response"))
  }
  r0 <- risk(0); r1 <- risk(1)
  c(reference = r0, comparator = r1, RD = r1 - r0, RR = r1 / r0)
}
weight_comparison <- do.call(rbind, lapply(list(mean_of_ratios = old_weights,
                                               predictive_ratio = new_weights), function(w) {
  long <- to_person_period(dat, paste0("Y", 1:5), paste0("A", 1:5), paste0("C", 1:5), weights = w)
  c(maximum_weight = max(w, na.rm = TRUE), point_risks(long, horizon = 4))
}))
write.csv(weight_comparison, file.path(out, "same-draw-weight-comparison.csv"))
print(weight_comparison)
cat("RISK_SET_COUNTS:", colSums(four_chain$risk_set), "\n")
cat("MAX_RHAT:", max(diagnostics[, 1]), "\n")
cat("POST_EVENT_ZERO_DIFFERENCE:", max(abs(post_event_zeros$weights_visit - four_chain$weights_visit), na.rm = TRUE), "\n")

cat("STAGE: carryover and treatment-confounder feedback simulations\n"); flush.console()
feedback_truth <- function(a) integrate(function(l1) {
  h1 <- plogis(-2 + 0.4 * l1 - 0.3 * a)
  h2 <- vapply(l1, function(l) integrate(function(e) {
    plogis(-2 + 0.4 * (0.8 * a + 0.4 * l + e) - a) * dnorm(e)
  }, -8, 8, rel.tol = 1e-9)$value, numeric(1))
  (h1 + (1 - h1) * h2) * dnorm(l1)
}, -8, 8, rel.tol = 1e-8)$value
truth <- list(carryover = c(reference = 0.415, comparator = 0.235),
              feedback = c(reference = feedback_truth(0), comparator = feedback_truth(1)))
records <- list()
for (scenario in names(truth)) for (replication in seq_len(reps)) {
  replicate_rhat <- NA_real_
  carryover <- scenario == "carryover"
  data <- simData(
    n = 2000, n_visits = 2, covariate_counts = c(1, 1),
    lmodel = if (carryover) NULL else list(NULL, list(c(A_prev = 0.8, L1_1 = 0.4))),
    amodel = if (carryover) list(c("(Intercept)" = 0), c("(Intercept)" = 0)) else
      list(c("(Intercept)" = 0, L1_1 = 0.6), c("(Intercept)" = 0, L1_2 = 0.6, A_prev = 0.4)),
    ymodel = if (carryover) list(c("(Intercept)" = qlogis(0.1)),
       c("(Intercept)" = qlogis(0.35), A_prev = qlogis(0.15) - qlogis(0.35))) else
      list(c("(Intercept)" = -2, L1_1 = 0.4, A = -0.3),
            c("(Intercept)" = -2, L1_2 = 0.4, A = -0.3, A_prev = -0.7)),
    y_type = "survival", seed = 10000 + replication
  )
  p1 <- if (carryover) rep(0.5, nrow(data)) else plogis(0.6 * data$L1_1)
  p2 <- if (carryover) rep(0.5, nrow(data)) else plogis(0.6 * data$L1_2 + 0.4 * data$A1)
  d1 <- dbinom(data$A1, 1, p1); d2 <- dbinom(data$A2, 1, p2)
  long <- to_person_period(data, c("Y1", "Y2"), c("A1", "A2"),
                            weights = cbind(0.5 / d1, 0.25 / (d1 * d2)))
  long$lagA <- ifelse(long$time == 1, 0, data$A1[long$id])
  full <- event ~ factor(time) * A + lagA + A:lagA
  risks <- list(weighted_history = point_risks(long, full),
                 weighted_current = point_risks(long))
  if (!carryover) {
    checkpoint <- file.path(out, paste0("feedback-independent-", replication, ".rds"))
    if (file.exists(checkpoint)) {
      sampled <- readRDS(checkpoint)
    } else {
      sampled <- callr::r(function(file, data, seed) {
        source(file, local = TRUE)
        fit_feedback_weights(data, seed)
      }, args = list(file = file.path(repo, "dev/feedback-weight-fit.R"),
                      data = data, seed = 200000 + replication))
      saveRDS(sampled, checkpoint)
    }
    bayes_weights <- sampled$weights
    replicate_rhat <- sampled$Rhat
    bayes_long <- to_person_period(data, c("Y1", "Y2"), c("A1", "A2"),
                                    weights = bayes_weights$weights_visit)
    bayes_long$lagA <- ifelse(bayes_long$time == 1, 0, data$A1[bayes_long$id])
    risks$bayesian_history <- point_risks(bayes_long, full)
    cat("FEEDBACK_REPLICATION:", replication, "MAX_RHAT:", replicate_rhat, "\n"); flush.console()
  }
  long$weights <- 1
  risks$unweighted_history <- point_risks(long, full)
  for (method in names(risks)) records[[length(records) + 1]] <- data.frame(
    scenario = scenario, replication = replication, method = method, t(risks[[method]]),
    Rhat = if (method == "bayesian_history") replicate_rhat else NA_real_
  )
}
records <- do.call(rbind, records)
summaries <- lapply(split(records, list(records$scenario, records$method), drop = TRUE), function(x) {
  target <- truth[[x$scenario[1]]]
  data.frame(scenario = x$scenario[1], method = x$method[1],
              reference = mean(x$reference), comparator = mean(x$comparator),
              RD = mean(x$RD), true_RD = target["comparator"] - target["reference"],
              MCSE_RD = sd(x$RD) / sqrt(nrow(x)),
              maximum_Rhat = if (any(!is.na(x$Rhat))) max(x$Rhat, na.rm = TRUE) else NA_real_)
})
summaries <- do.call(rbind, summaries); rownames(summaries) <- NULL
write.csv(records, file.path(out, "simulation-replicates.csv"), row.names = FALSE)
write.csv(summaries, file.path(out, "simulation-summary.csv"), row.names = FALSE)
saveRDS(list(truth = truth, vignette = vignette_results, weights = weight_comparison,
             simulations = summaries), file.path(out, "validation-results.rds"))
print(summaries)
cat("COMPLETED: all methodological validation scenarios\n")
