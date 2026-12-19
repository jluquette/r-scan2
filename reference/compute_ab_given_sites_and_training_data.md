# Estimate allele balance at sites from training SNPs

Estimates the local allele balance at each site with
[`infer_gp1()`](https://jluquette.github.io/r-scan2/reference/infer_gp1.md),
using each chromosome's fitted model parameters. Used by
[`compute_ab_estimates()`](https://jluquette.github.io/r-scan2/reference/compute_ab_estimates.md)
and the spatial sensitivity steps.

## Usage

``` r
compute_ab_given_sites_and_training_data(
  sites,
  training.hsnps,
  ab.fits,
  quiet = FALSE,
  estimator = getOption("scan2.ab.estimator", "auto")
)
```

## Arguments

- sites:

  A data.frame of sites with columns `chr` and `pos`, sorted by position
  within each chromosome.

- training.hsnps:

  Training SNPs (see
  [`get_training_sites_for_abmodel()`](https://jluquette.github.io/r-scan2/reference/get_training_sites_for_abmodel.md)).

- ab.fits:

  Model parameters: a data.frame with columns `a`, `b`, `c` and `d` and
  one row per chromosome, named by chromosome (the `ab.fits` slot of a
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object).

- quiet:

  If `FALSE`, report progress and timings.

- estimator:

  `"auto"`, `"kalman"` or `"per_site"` (see
  [`abmodel_kernels()`](https://jluquette.github.io/r-scan2/reference/abmodel_kernels.md)).
  The Kalman estimator uses all of `training.hsnps` on each chromosome,
  so pass the whole chromosome's training SNPs.

## Value

A
[data.table::data.table](https://rdrr.io/pkg/data.table/man/data.table.html)
with columns `gp.mu` and `gp.sd`, one row per site (see
[`infer_gp1()`](https://jluquette.github.io/r-scan2/reference/infer_gp1.md));
an empty data.frame with those columns if there are no sites.

## Details

The model is fit separately per chromosome, so sites are processed one
chromosome at a time. Sites that are training SNPs are estimated with
themselves left out.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other allele balance model: estimates at candidate sites:
[`adjust_phase()`](https://jluquette.github.io/r-scan2/reference/adjust_phase.md),
[`approx_abmodel_covariance()`](https://jluquette.github.io/r-scan2/reference/approx_abmodel_covariance.md),
[`binomial_effect_on_correlation()`](https://jluquette.github.io/r-scan2/reference/binomial_effect_on_correlation.md),
[`compute_nearest()`](https://jluquette.github.io/r-scan2/reference/compute_nearest.md),
[`find_nearest_germline()`](https://jluquette.github.io/r-scan2/reference/find_nearest_germline.md),
[`get_distance_distn()`](https://jluquette.github.io/r-scan2/reference/get_distance_distn.md),
[`get_training_sites_for_abmodel_by_range()`](https://jluquette.github.io/r-scan2/reference/get_training_sites_for_abmodel.md),
[`resample_germline()`](https://jluquette.github.io/r-scan2/reference/resample_germline.md)

## Examples

``` r
x <- example_scan2()
sites <- x@gatk[somatic.candidate == TRUE][1:5, .(chr, pos)]
compute_ab_given_sites_and_training_data(sites,
    training.hsnps=get_training_sites_for_abmodel(x, region=NULL),
    ab.fits=x@ab.fits, quiet=TRUE)
#>        gp.mu    gp.sd
#>        <num>    <num>
#> 1: 0.3039880 1.724699
#> 2: 0.4406746 1.292062
#> 3: 0.1745293 1.230294
#> 4: 0.1744046 1.230497
#> 5: 0.2740401 1.318489
```
