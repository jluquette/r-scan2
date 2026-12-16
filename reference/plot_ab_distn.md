# Plot the allele balance distribution

Plots the density of observed VAFs (`type="af"`) or of the model's
allele balance estimates (`type="ab"`) at germline heterozygous SNP
training sites, from
[`ab_distn()`](https://jluquette.github.io/r-scan2/reference/ab_distn.md).
A well-balanced amplification gives a peak near 0.5; a wide or flat
distribution means strong allelic imbalance.

## Usage

``` r
plot_ab_distn(x, type = c("af", "ab"), ...)

# S4 method for class 'SCAN2'
plot_ab_distn(x, type = c("af", "ab"), ...)

# S4 method for class 'summary.SCAN2'
plot_ab_distn(x, type = c("af", "ab"), ...)

# S4 method for class 'list'
plot_ab_distn(x, type = c("af", "ab"), ...)

helper_plot_ab_distn(abmat, ...)
```

## Arguments

- x:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  or
  [summary.SCAN2](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)
  object, or a non-empty list whose elements are all `SCAN2` or all
  `summary.SCAN2` objects.

- type:

  `"af"` for observed VAF or `"ab"` for the allele balance estimate.

- ...:

  Passed to
  [`graphics::matplot()`](https://rdrr.io/r/graphics/matplot.html).

- abmat:

  A matrix from
  [`ab_distn()`](https://jluquette.github.io/r-scan2/reference/ab_distn.md):
  the grid, then one density column per cell.

## Value

Called to draw a plot; the return value is not meaningful.

## Details

A list of objects is drawn as one curve per cell (thinner lines when
there are more than five). `helper_plot_ab_distn()` plots a matrix from
[`ab_distn()`](https://jluquette.github.io/r-scan2/reference/ab_distn.md).
[`stats::density()`](https://rdrr.io/r/stats/density.html) may warn that
the bandwidth ignores the weights; this is expected.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other plotting:
[`plot_ab()`](https://jluquette.github.io/r-scan2/reference/plot_ab.md),
[`plot_abmodel_cov()`](https://jluquette.github.io/r-scan2/reference/plot_abmodel_cov.md),
[`plot_binned_counts()`](https://jluquette.github.io/r-scan2/reference/plot_binned_counts.md),
[`plot_depth_profile()`](https://jluquette.github.io/r-scan2/reference/plot_depth_profile.md),
[`plot_dp_distn()`](https://jluquette.github.io/r-scan2/reference/plot_dp_distn.md),
[`plot_gc_bias()`](https://jluquette.github.io/r-scan2/reference/plot_gc_bias.md),
[`plot_gp_confidence()`](https://jluquette.github.io/r-scan2/reference/plot_gp_confidence.md),
[`plot_mapd()`](https://jluquette.github.io/r-scan2/reference/plot_mapd.md),
[`plot_mutburden()`](https://jluquette.github.io/r-scan2/reference/plot_mutburden.md),
[`plot_mutsig_rescue()`](https://jluquette.github.io/r-scan2/reference/plot_mutsig_rescue.md),
[`plot_region()`](https://jluquette.github.io/r-scan2/reference/plot_region.md),
[`plot_sbs96()`](https://jluquette.github.io/r-scan2/reference/plot_sbs96.md),
[`plot_sensitivity()`](https://jluquette.github.io/r-scan2/reference/plot_sensitivity.md),
[`plot_sensitivity_covs()`](https://jluquette.github.io/r-scan2/reference/plot_sensitivity_covs.md),
[`plot_shared()`](https://jluquette.github.io/r-scan2/reference/plot_shared.md),
[`plot_target_fdr_effect()`](https://jluquette.github.io/r-scan2/reference/plot_target_fdr_effect.md)

## Examples

``` r
s <- example_scan2(summary=TRUE)
plot_ab_distn(s)
#> Warning: Selecting bandwidth *not* using 'weights'

plot_ab_distn(list(s, s), type="ab", col=1:2)
#> Warning: Selecting bandwidth *not* using 'weights'
#> Warning: Selecting bandwidth *not* using 'weights'
```
