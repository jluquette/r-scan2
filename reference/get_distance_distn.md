# Histogram of distances to the nearest germline SNP

Bins distances into a 50-break histogram whose densities sum to 1. Used
by
[`resample_germline()`](https://jluquette.github.io/r-scan2/reference/resample_germline.md),
which passes log10 distances, so the default range of 1 to 5 covers 10
bp to 100 kb.

## Usage

``` r
get_distance_distn(d, min = 1, max = 5)
```

## Arguments

- d:

  Numeric vector of (log10) distances to the nearest heterozygous SNP.

- min, max:

  Only values in `[min, max]` are binned.

## Value

A `histogram` object from
[`graphics::hist()`](https://rdrr.io/r/graphics/hist.html) whose
`density` element has been rescaled to sum to 1 (a probability per bin
rather than a density).

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other allele balance model: estimates at candidate sites:
[`adjust_phase()`](https://jluquette.github.io/r-scan2/reference/adjust_phase.md),
[`approx_abmodel_covariance()`](https://jluquette.github.io/r-scan2/reference/approx_abmodel_covariance.md),
[`binomial_effect_on_correlation()`](https://jluquette.github.io/r-scan2/reference/binomial_effect_on_correlation.md),
[`compute_ab_given_sites_and_training_data()`](https://jluquette.github.io/r-scan2/reference/compute_ab_given_sites_and_training_data.md),
[`compute_nearest()`](https://jluquette.github.io/r-scan2/reference/compute_nearest.md),
[`find_nearest_germline()`](https://jluquette.github.io/r-scan2/reference/find_nearest_germline.md),
[`get_training_sites_for_abmodel_by_range()`](https://jluquette.github.io/r-scan2/reference/get_training_sites_for_abmodel.md),
[`resample_germline()`](https://jluquette.github.io/r-scan2/reference/resample_germline.md)

## Examples

``` r
set.seed(1)
h <- get_distance_distn(log10(rexp(1000, rate=1/2000)))
sum(h$density)
#> [1] 1
plot(h$mids, h$density, type="h", xlab="log10 distance", ylab="probability")
```
