for (outcome_family in c("gaussian", "binomial")) {
  for (effect_type in c("sq", "cum")) {
    test_that(paste(outcome_family, effect_type, "bootstrap agrees with weighted regression"), {
      set.seed(1204)
      dat <- data.frame(A1 = rep(c(0, 0, 1, 1), 50), A2 = rep(c(0, 1, 0, 1), 50))
      dat$total <- dat$A1 + dat$A2
      dat$Y <- if (outcome_family == "binomial") {
        rbinom(nrow(dat), 1, plogis(-1 + 0.4 * dat$A1 + 0.7 * dat$A2))
      } else {
        2 + 0.4 * dat$A1 + 0.7 * dat$A2 + rnorm(nrow(dat))
      }
      formula <- if (effect_type == "cum") Y ~ total else Y ~ A1 + A2
      weights <- seq(0.5, 1.5, length.out = nrow(dat))
      args <- list(ymodel = formula, nvisit = 2, treatment_effect_type = effect_type,
                   family = outcome_family, data = dat, wmean = weights,
                   nboot = 12, seed = 731)

      serial <- do.call(bayesmsm, c(args, list(parallel = FALSE)))
      parallel_fit <- do.call(bayesmsm, c(args, list(parallel = TRUE, ncore = 2)))
      expect_equal(serial, parallel_fit, tolerance = 1e-12)
      metric <- if (outcome_family == "binomial" && effect_type == "cum") "OR" else "RD"
      expect_gt(sd(serial$bootdata[[metric]]), 0)
      expect_equal(length(unique(serial$bootdata[[metric]])), args$nboot)

      # Independently fit the first bootstrap draw with standard weighted regression.
      set.seed(args$seed)
      draw_weights <- as.vector(MCMCpack::rdirichlet(1, rep(1, nrow(dat)))) * weights
      design <- model.matrix(formula, dat)
      beta <- if (outcome_family == "binomial") {
        suppressWarnings(glm.fit(design, dat$Y, weights = draw_weights,
                                 family = binomial())$coefficients)
      } else {
        lm.wfit(design, dat$Y, w = draw_weights)$coefficients
      }
      expected_ref <- unname(beta[1])
      expected_comp <- unname(beta[1] + if (effect_type == "cum") 2 * beta[2] else sum(beta[-1]))
      if (outcome_family == "binomial") {
        expected_ref <- plogis(expected_ref)
        expected_comp <- plogis(expected_comp)
        expect_true(all(serial$bootdata$effect_reference >= 0 & serial$bootdata$effect_reference <= 1))
        expect_true(all(serial$bootdata$effect_comparator >= 0 & serial$bootdata$effect_comparator <= 1))
        ref <- serial$bootdata$effect_reference
        comp <- serial$bootdata$effect_comparator
        expect_equal(serial$bootdata$OR, (comp / (1 - comp)) / (ref / (1 - ref)))
        if (effect_type == "sq") {
          expect_equal(serial$bootdata$RD, comp - ref)
          expect_equal(serial$bootdata$RR, comp / ref)
        } else {
          expect_equal(rownames(summary_bayesmsm(serial)), c("Reference", "Comparator", "OR"))
        }
      } else {
        expect_equal(serial$bootdata$RD, serial$bootdata$effect_comparator - serial$bootdata$effect_reference)
      }
      expect_equal(serial$bootdata$effect_reference[1], expected_ref, tolerance = 1e-3)
      expect_equal(serial$bootdata$effect_comparator[1], expected_comp, tolerance = 1e-3)
    })
  }
}
