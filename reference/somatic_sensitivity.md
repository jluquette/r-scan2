# Genome-wide somatic sensitivity summary

Summarizes, for each mutation type and allele type, the sensitivity
measured on germline training sites and the distribution of predicted
somatic sensitivity over the genome's windows.
[`compute_sensitivity_models()`](https://jluquette.github.io/r-scan2/reference/compute_sensitivity_models.md)
stores this in `object@spatial.sensitivity$somatic.sensitivity`.

## Usage

``` r
somatic_sensitivity(
  object,
  data = object@spatial.sensitivity$data,
  muttype = c("snv", "indel"),
  alleletype = c("both", "maj", "min"),
  keep.germline.zeros = FALSE
)
```

## Arguments

- object:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object on which
  [`compute_sensitivity_models()`](https://jluquette.github.io/r-scan2/reference/compute_sensitivity_models.md)
  has been run.

- data:

  The sensitivity window table; by default
  `object@spatial.sensitivity$data`. Give `data` instead of `object` to
  use another table.

- muttype:

  One or more of `"snv"` and `"indel"`.

- alleletype:

  One or more of `"both"`, `"maj"` and `"min"`.

- keep.germline.zeros:

  If `TRUE`, include windows with no germline training sites.

## Value

A named list with one element per `muttype`: a matrix with one column
per `alleletype` and rows `germline.training` (fraction of training
sites called), `predicted.somatic.mean`, `predicted.somatic.stdev`,
`predicted.somatic.q25` and `predicted.somatic.q75`. An error if both
`object` and `data` are given.

## Details

Windows without a prediction are excluded. Unless `keep.germline.zeros`
is `TRUE`, windows without germline training sites are excluded too,
which makes the predicted values comparable to the germline measurement
(which cannot cover such windows). Keeping them may give a better
genome-wide extrapolation, since germline sites cannot inform regions
without them.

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
[`experimental_mutburden_estimators()`](https://jluquette.github.io/r-scan2/reference/experimental_mutburden_estimators.md),
[`model_somatic_sensitivity()`](https://jluquette.github.io/r-scan2/reference/model_somatic_sensitivity.md),
[`select_muttype_and_alleletype()`](https://jluquette.github.io/r-scan2/reference/select_muttype_and_alleletype.md),
[`sim_negbin_estimator()`](https://jluquette.github.io/r-scan2/reference/sim_negbin_estimator.md)

## Examples

``` r
x <- example_scan2()
somatic_sensitivity(x)
#> $snv
#>                                 both          maj          min
#> germline.training       1.423027e-02 2.793296e-02 2.551020e-03
#> predicted.somatic.mean  1.516714e-02 2.624830e-02 2.606112e-12
#> predicted.somatic.stdev 3.983087e-02 7.050586e-02 3.045310e-13
#> predicted.somatic.q25   3.019922e-07 3.042818e-14 2.406562e-12
#> predicted.somatic.q75   1.336036e-02 2.319716e-02 2.784796e-12
#> 
#> $indel
#>                                 both          maj          min
#> germline.training       0.000000e+00 0.000000e+00 0.000000e+00
#> predicted.somatic.mean  7.757724e-12 7.740430e-12 7.735322e-12
#> predicted.somatic.stdev 2.840313e-13 1.760266e-13 4.033911e-13
#> predicted.somatic.q25   7.542996e-12 7.627153e-12 7.491721e-12
#> predicted.somatic.q75   7.917417e-12 7.850947e-12 7.953412e-12
#> 
somatic_sensitivity(data=x@spatial.sensitivity$data, muttype="snv", alleletype="maj")
#> $snv
#>                                  maj
#> germline.training       2.793296e-02
#> predicted.somatic.mean  2.624830e-02
#> predicted.somatic.stdev 7.050586e-02
#> predicted.somatic.q25   3.042818e-14
#> predicted.somatic.q75   2.319716e-02
#> 
```
