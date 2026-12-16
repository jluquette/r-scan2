# Plot the single cell depth distribution

Plots the number of genomic bases at each sequencing depth in the single
cell, from
[`dp_distn()`](https://jluquette.github.io/r-scan2/reference/dp_distn.md),
with a dot at each cell's mean depth. Depth 0 is left out and the x axis
ends at the largest 75th depth percentile among the cells.

## Usage

``` r
plot_dp_distn(x, ...)

# S4 method for class 'SCAN2'
plot_dp_distn(x, ...)

# S4 method for class 'summary.SCAN2'
plot_dp_distn(x, ...)

# S4 method for class 'list'
plot_dp_distn(x, ...)

helper_plot_dp_distn(dpmat, ...)
```

## Arguments

- x:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  or
  [summary.SCAN2](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)
  object, or a non-empty list whose elements are all `SCAN2` or all
  `summary.SCAN2` objects.

- ...:

  Passed to
  [`graphics::matplot()`](https://rdrr.io/r/graphics/matplot.html) and
  [`graphics::points()`](https://rdrr.io/r/graphics/points.html).

- dpmat:

  A matrix from
  [`dp_distn()`](https://jluquette.github.io/r-scan2/reference/dp_distn.md):
  depth (from 0), then one column of base counts per cell.

## Value

Called to draw a plot; the return value is not meaningful.

## Details

A list of objects is drawn as one curve per cell. See
[`plot_depth_profile()`](https://jluquette.github.io/r-scan2/reference/plot_depth_profile.md)
for single cell depth against bulk depth. `helper_plot_dp_distn()` plots
a matrix from
[`dp_distn()`](https://jluquette.github.io/r-scan2/reference/dp_distn.md).

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other plotting:
[`plot_ab()`](https://jluquette.github.io/r-scan2/reference/plot_ab.md),
[`plot_ab_distn()`](https://jluquette.github.io/r-scan2/reference/plot_ab_distn.md),
[`plot_abmodel_cov()`](https://jluquette.github.io/r-scan2/reference/plot_abmodel_cov.md),
[`plot_binned_counts()`](https://jluquette.github.io/r-scan2/reference/plot_binned_counts.md),
[`plot_depth_profile()`](https://jluquette.github.io/r-scan2/reference/plot_depth_profile.md),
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
plot_dp_distn(s)
```
