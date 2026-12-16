# Plot MAPD, a measure of amplification uniformity

Plots the median absolute pairwise difference (MAPD) of the cell's
binned read depth, from
[`mapd()`](https://jluquette.github.io/r-scan2/reference/mapd.md). Lower
MAPD means more uniform amplification.

## Usage

``` r
plot_mapd(x, type = c("curve", "canonical"), ...)

# S4 method for class 'SCAN2'
plot_mapd(x, type = c("curve", "canonical"), ...)

# S4 method for class 'summary.SCAN2'
plot_mapd(x, type = c("curve", "canonical"), ...)

# S4 method for class 'list'
plot_mapd(x, type = c("curve", "canonical"), ...)

helper_plot_mapd(mapds, type = c("curve", "canonical"), ...)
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

  `"curve"` for MAPD by bin size or `"canonical"` for one value per
  cell.

- ...:

  Passed to
  [`graphics::matplot()`](https://rdrr.io/r/graphics/matplot.html) or
  [`graphics::barplot()`](https://rdrr.io/r/graphics/barplot.html).

- mapds:

  Output of
  [`mapd()`](https://jluquette.github.io/r-scan2/reference/mapd.md) with
  the same `type`.

## Value

Called to draw a plot; the return value is not meaningful.

## Details

With `type="curve"`, MAPD is drawn against bin size (log scale), one
line per cell. With `type="canonical"`, a bar plot shows one MAPD per
cell, with the cell names below the bars. Currently `type="canonical"`
fails for a single object; use a list.

`helper_plot_mapd()` plots the output of
[`mapd()`](https://jluquette.github.io/r-scan2/reference/mapd.md).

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
[`plot_dp_distn()`](https://jluquette.github.io/r-scan2/reference/plot_dp_distn.md),
[`plot_gc_bias()`](https://jluquette.github.io/r-scan2/reference/plot_gc_bias.md),
[`plot_gp_confidence()`](https://jluquette.github.io/r-scan2/reference/plot_gp_confidence.md),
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
plot_mapd(s)

plot_mapd(list(s, s), type="canonical")
```
