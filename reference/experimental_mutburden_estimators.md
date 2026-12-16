# Compare the experimental and standard mutation burden estimates

`experimental_mutburden_estimators()` collects the burden estimates of
the experimental spatial sensitivity estimators stored in a
[SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
object. `compare_mutburden_estimators()` puts them next to the standard
SCAN2 burden from
[`mutburden()`](https://jluquette.github.io/r-scan2/reference/mutburden.md).

## Usage

``` r
experimental_mutburden_estimators(
  object,
  muttype,
  estimators = c("sim.negbin.estimates", "poisson.estimates", "negbin.estimates",
    "mean.estimates")
)

compare_mutburden_estimators(object, muttype = c("snv", "indel"))
```

## Arguments

- object:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object on which
  [`compute_sensitivity_models()`](https://jluquette.github.io/r-scan2/reference/compute_sensitivity_models.md)
  has been run.

- muttype:

  `"snv"` or `"indel"`. For `compare_mutburden_estimators()`, one or
  both.

- estimators:

  Names of the estimators to report.

## Value

`experimental_mutburden_estimators()`: a matrix with one column per
estimator and rows `maj`, `min`, `both` and `equal.assumption`.
`compare_mutburden_estimators()`: a named list with one matrix per
`muttype`, with a row `original.estimator` and one row per experimental
estimator, rounded to one decimal.

## Details

The experimental estimates are those computed by
[`estimate_burden_by_spatial_sensitivity()`](https://jluquette.github.io/r-scan2/reference/estimate_burden_by_spatial_sensitivity.md)
during
[`compute_sensitivity_models()`](https://jluquette.github.io/r-scan2/reference/compute_sensitivity_models.md);
see
[`sim_negbin_estimator()`](https://jluquette.github.io/r-scan2/reference/sim_negbin_estimator.md)
for the methods. The standard estimate applies to both alleles, so its
`maj`, `min` and `equal.assumption` entries are `NA`.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other sensitivity and mutation burden:
[`assess_covariate()`](https://jluquette.github.io/r-scan2/reference/assess_covariate.md),
[`compute_spatial_sensitivity_abmodel()`](https://jluquette.github.io/r-scan2/reference/compute_spatial_sensitivity_abmodel.md),
[`count_germline_sites_for_sens()`](https://jluquette.github.io/r-scan2/reference/count_germline_sites_for_sens.md),
[`estimate_burden_by_spatial_sensitivity()`](https://jluquette.github.io/r-scan2/reference/estimate_burden_by_spatial_sensitivity.md),
[`model_somatic_sensitivity()`](https://jluquette.github.io/r-scan2/reference/model_somatic_sensitivity.md),
[`select_muttype_and_alleletype()`](https://jluquette.github.io/r-scan2/reference/select_muttype_and_alleletype.md),
[`sim_negbin_estimator()`](https://jluquette.github.io/r-scan2/reference/sim_negbin_estimator.md),
[`somatic_sensitivity()`](https://jluquette.github.io/r-scan2/reference/somatic_sensitivity.md)

## Examples

``` r
x <- example_scan2()
experimental_mutburden_estimators(x, "snv")
#>                  sim.negbin.estimates poisson.estimates negbin.estimates
#> maj                                 0      1.935140e-08                0
#> min                                 0      3.160509e-10                0
#> both                                0      3.388832e-08                0
#> equal.assumption                    0      3.870281e-08                0
#>                  mean.estimates
#> maj                           0
#> min                         NaN
#> both                          0
#> equal.assumption              0
compare_mutburden_estimators(x)
#> Warning: indel mutation burden estimates ARE NOT VALID (cross-sample panel insufficiency)!
#> $snv
#>                      maj min both equal.assumption
#> original.estimator    NA  NA   NA               NA
#> sim.negbin.estimates   0   0    0                0
#> poisson.estimates      0   0    0                0
#> negbin.estimates       0   0    0                0
#> mean.estimates         0 NaN    0                0
#> 
#> $indel
#>                      maj min both equal.assumption
#> original.estimator    NA  NA   NA               NA
#> sim.negbin.estimates   0   0    0                0
#> poisson.estimates      0   0    0                0
#> negbin.estimates       0   0    0                0
#> mean.estimates       NaN NaN  NaN              NaN
#> 
```
