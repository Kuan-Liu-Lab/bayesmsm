# Convert wide longitudinal data to person-period format for discrete-time survival

This function reshapes a wide data set (one row per unit, one column per
visit for the event indicator, treatment and censoring) into
person-period format (one row per unit per visit interval at risk), as
required by `bayesmsm_surv`. A unit contributes rows from visit 1 up to
and including the visit of its first event, or up to the last visit
before it is censored or its event indicator is missing. For example, a
unit whose first event occurs at visit 3 contributes three rows with
event = 0, 0, 1. Supply the same event columns to
[`bayesweight()`](https://kuan-liu-lab.github.io/bayesmsm/reference/bayesweight.md)
or
[`bayesweight_cen()`](https://kuan-liu-lab.github.io/bayesmsm/reference/bayesweight_cen.md)
before reshaping, so post-event measurements are excluded from the
weight models too. The interval ordering is covariates, treatment,
censoring, then event assessment. Treatment recorded after an event
assessment must be shifted to the interval whose outcome it precedes;
reshaping does not infer or change temporal alignment.

## Usage

``` r
to_person_period(
  data,
  event,
  treatment = NULL,
  censor = NULL,
  weights = NULL,
  id = NULL,
  baseline = NULL,
  time_name = "time",
  event_name = "event",
  treatment_name = "A"
)
```

## Arguments

- data:

  A data frame in wide format with exactly one row per unit.

- event:

  Character vector of the per-visit event indicator columns, in temporal
  order (e.g. `c("Y1", "Y2", "Y3")`). `Yj = 1` if the first event
  occurred during interval j.

- treatment:

  Optional character vector of the per-visit treatment columns, in the
  same order as `event`. They are stacked into a single column named by
  `treatment_name`.

- censor:

  Optional character vector of the per-visit censoring indicators, in
  the same order as `event`. `Cj = 1` means the unit was lost to
  follow-up during interval j before its event status was ascertained,
  so interval j and later intervals are not included.

- weights:

  Optional matrix (or data frame) of interval-specific weights with one
  row per unit and one column per visit, such as `weights_visit` from
  `bayesweight` or `bayesweight_cen`. The weight for interval j is
  stored in the column `weights`.

- id:

  Optional name of the unit identifier column. If NULL (default), units
  are numbered by row and stored in a column named `id`.

- baseline:

  Optional character vector of columns (e.g. baseline covariates) to
  copy to every row of the unit.

- time_name:

  Name of the interval index column in the output. The default is
  "time".

- event_name:

  Name of the event indicator column in the output. The default is
  "event".

- treatment_name:

  Name of the stacked treatment column in the output. The default is
  "A".

## Value

A data frame in person-period format with columns for the unit
identifier, the interval index (1, 2, ...), the event indicator, the
stacked treatment (if supplied), the interval-specific weight (if
supplied) and the `baseline` columns.

## Examples

``` r
wide <- data.frame(Y1 = c(0, 0, 1), Y2 = c(0, 1, NA), Y3 = c(1, NA, NA),
                   A1 = c(1, 0, 1), A2 = c(1, 0, NA), A3 = c(1, NA, NA))
to_person_period(wide,
                 event = c("Y1", "Y2", "Y3"),
                 treatment = c("A1", "A2", "A3"))
#>   id time event A
#> 1  1    1     0 1
#> 2  1    2     0 1
#> 3  1    3     1 1
#> 4  2    1     0 0
#> 5  2    2     1 0
#> 6  3    1     1 1
```
