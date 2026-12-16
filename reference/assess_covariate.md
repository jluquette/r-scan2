# Measured and predicted sensitivity by covariate value

Bins the sensitivity windows by the value of one covariate of the
sensitivity model and, for each bin, reports the sensitivity measured on
germline training sites and the mean predicted sensitivity, for SNVs and
indels on the major and minor alleles. Use it to see how one covariate
relates to sensitivity and how well the model follows it.

## Usage

``` r
assess_covariate(object, cov, cov.bin.digits = 2)
```

## Arguments

- object:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object on which
  [`compute_sensitivity_models()`](https://jluquette.github.io/r-scan2/reference/compute_sensitivity_models.md)
  has been run.

- cov:

  Covariate name, as it appears among the model coefficients, e.g.
  `"abs(gp.mu)"`, `"gp.sd"` or `"mean.sc.dp"`.

- cov.bin.digits:

  Number of decimals for binning continuous covariates.

## Value

A
[data.table::data.table](https://rdrr.io/pkg/data.table/man/data.table.html)
with one row per covariate bin, ordered by `cov`, with columns `cov`
(bin value), `cov.name`, measured sensitivities `snv.sens.maj`,
`snv.sens.min`, `indel.sens.maj`, `indel.sens.min` (`NaN` for bins with
no training sites), predicted sensitivities `pred.snv.sens.maj` etc.,
and `n.tiles`.

## Details

Covariates are binned as follows: `"abs(gp.mu)"` and `"gp.sd"`, absolute
value rounded to `cov.bin.digits`; `"mean.sc.dp"`, rounded to an
integer; `"norm.mean.sc.dp"`, rounded to `cov.bin.digits`;
`"I(log10(1 + mean.sc.dp))"`, that transform of `mean.sc.dp` rounded to
`cov.bin.digits`; a sex chromosome indicator such as `"is.XTRUE"` (the
name of the model coefficient), `TRUE` or `FALSE`. Any other name must
be a column of the window table and is used as is. Windows with no bulk
depth (essentially unassembled regions) are excluded.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other sensitivity and mutation burden:
[`compute_spatial_sensitivity_abmodel()`](https://jluquette.github.io/r-scan2/reference/compute_spatial_sensitivity_abmodel.md),
[`count_germline_sites_for_sens()`](https://jluquette.github.io/r-scan2/reference/count_germline_sites_for_sens.md),
[`estimate_burden_by_spatial_sensitivity()`](https://jluquette.github.io/r-scan2/reference/estimate_burden_by_spatial_sensitivity.md),
[`experimental_mutburden_estimators()`](https://jluquette.github.io/r-scan2/reference/experimental_mutburden_estimators.md),
[`model_somatic_sensitivity()`](https://jluquette.github.io/r-scan2/reference/model_somatic_sensitivity.md),
[`select_muttype_and_alleletype()`](https://jluquette.github.io/r-scan2/reference/select_muttype_and_alleletype.md),
[`sim_negbin_estimator()`](https://jluquette.github.io/r-scan2/reference/sim_negbin_estimator.md),
[`somatic_sensitivity()`](https://jluquette.github.io/r-scan2/reference/somatic_sensitivity.md)

## Examples

``` r
x <- example_scan2()
head(assess_covariate(x, "gp.sd"))
#>      cov cov.name snv.sens.maj snv.sens.min pred.snv.sens.maj pred.snv.sens.min
#>    <num>   <char>        <num>        <num>             <num>             <num>
#> 1:  0.09    gp.sd          0.0          0.0        0.48474275      2.693969e-12
#> 2:  0.11    gp.sd          0.2          0.0        0.07601694      2.321385e-12
#> 3:  0.12    gp.sd          0.5          0.0        0.05406709      2.578822e-12
#> 4:  0.13    gp.sd          0.0          0.2        0.03729127      2.616354e-12
#> 5:  0.14    gp.sd          0.0          0.0        0.06414278      2.462141e-12
#> 6:  0.15    gp.sd          0.0          0.0        0.20815309      2.675921e-12
#>    indel.sens.maj indel.sens.min pred.indel.sens.maj pred.indel.sens.min
#>             <num>          <num>               <num>               <num>
#> 1:            NaN            NaN        8.136951e-12        6.455644e-12
#> 2:            NaN            NaN        7.748693e-12        6.897686e-12
#> 3:            NaN            NaN        7.791243e-12        6.909309e-12
#> 4:            NaN            NaN        7.794259e-12        7.060423e-12
#> 5:              0              0        7.753947e-12        6.894417e-12
#> 6:            NaN            NaN        7.856305e-12        6.902014e-12
#>    n.tiles
#>      <int>
#> 1:       1
#> 2:       2
#> 3:       2
#> 4:       3
#> 5:       6
#> 6:       3
```
