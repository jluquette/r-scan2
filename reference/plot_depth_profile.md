# Plot single cell depth against bulk depth

Draws a 2D histogram of the number of genomic positions at each
combination of single cell depth (x axis) and matched bulk depth (y
axis). Use it to see the depth distribution of the cell, how uneven its
amplification is, and how it compares to the bulk.

## Usage

``` r
plot_depth_profile(object, maxdp, keep.zero = FALSE, quantile = 0.99)

# S4 method for class 'SCAN2'
plot_depth_profile(object, maxdp, keep.zero = FALSE, quantile = 0.99)

# S4 method for class 'summary.SCAN2'
plot_depth_profile(object, maxdp, keep.zero = FALSE, quantile = 0.99)

helper_plot_depth_profile(d, sex.ds, maxdp, keep.zero = FALSE, quantile = 0.99)
```

## Arguments

- object:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  or
  [summary.SCAN2](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)
  object.

- maxdp:

  Highest depth in the depth table. Defaults to the depth at which the
  table was clamped (`clamp.dp`).

- keep.zero:

  If `TRUE`, keep positions with depth 0.

- quantile:

  Fraction of positions (along each axis) that the plotted range covers.

- d:

  A matrix of position counts, single cell depth by bulk depth starting
  at 0, such as from
  [`dptab()`](https://jluquette.github.io/r-scan2/reference/dptab.md).
  Its dimnames names label the axes.

- sex.ds:

  A list of such matrices for the sex chromosomes, named by chromosome;
  may be empty.

## Value

Called to draw a plot; the return value is not meaningful.

## Details

The autosomes are drawn in one panel and, if the object has them, each
sex chromosome in another panel with the same axes. Colors use the
viridis scale. By default positions with depth 0 in either sample are
left out, because they usually swamp the rest of the plot. Each axis is
cut where `quantile` of the positions have been reached.

`helper_plot_depth_profile()` plots depth tables directly.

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
plot_depth_profile(s)

plot_depth_profile(s, quantile=0.9)
```
