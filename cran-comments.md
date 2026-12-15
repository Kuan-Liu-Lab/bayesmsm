## Update

This updates the CRAN release 1.0.0 to 1.1.1. It corrects posterior-predictive
weight aggregation and enforces explicit event-free risk sets before estimating
assignment models. It also adds weighted pooled logistic survival models,
cumulative visit weights, person-period conversion, and simulation of survival,
treatment carryover, and treatment-confounder feedback. Details are in NEWS.md.

## Test environments

Checked on Windows 11 x64 on 2026-12-15, using:

* R 4.6.2 (current release).
* R-devel 4.7.0, snapshot 2026-12-14 r91093 (downloaded 2026-12-15).
* JAGS 5.0.3, rjags 5-6, and R2jags 0.9-0 in both environments.

R-devel used the current CRAN packages installed in the release-R library.

## Check results

The same source tarball passed `R CMD check --as-cran --run-donttest --timings`
in both environments with:

* 0 errors, 0 warnings, 0 notes.
* 213 passing test assertions, 0 test warnings, 0 skipped tests.

Incoming checks, dependencies, examples, all three vignettes and their rebuilds,
and the PDF and HTML manuals passed. Package URLs were also checked separately.

## Runtime

Wall-clock measurements on the maintainer's machine, with R package dependencies
and JAGS already installed:

| Stage | Seconds |
| --- | ---: |
| Source build, including all vignettes | 22.72 |
| Separate source installation | 7.31 |
| Full check on R release | 116.38 |
| Full check on R-devel | 122.68 |

The source build, separate installation, and full release-R check together took
146.41 seconds (2 minutes 26 seconds). Individual help examples took less than
one second each. Examples, tests, and evaluated vignette code request at most
two parallel workers.

The two existing vignettes retain their small demonstration runs (200 MCMC
iterations and 50 bootstrap draws). The survival vignette has `eval = FALSE`
and includes output from a separate real JAGS run. Its expensive demonstration
does not run during builds or checks; its functions are exercised by executable
help examples and regression tests, including a real JAGS integration test.

Regression checks independently verify the ratio of posterior mean cumulative
probabilities, equivalence of post-event zeros and NAs before JAGS fitting,
rare-history numerical stability, and a known carryover risk difference.
All six seeded legacy simulation scenarios are unchanged when the new optional
covariate models are omitted. Longer four-chain and 30-replicate methodological
validations are maintainer scripts in dev/, excluded by .Rbuildignore.

## Reverse dependencies

The current CRAN source-package index has no reverse Depends, Imports,
LinkingTo, Suggests, or Enhances dependencies on bayesmsm (checked 2026-12-15).
