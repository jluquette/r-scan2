# Plot GC content bias of read depth

Plots the cell's read depth against the GC content of large genomic
bins, with the GC bias curve from
[`gc_bias()`](https://jluquette.github.io/r-scan2/reference/gc_bias.md).
Strong curvature means amplification or sequencing favored GC-rich or
GC-poor DNA.

## Usage

``` r
plot_gc_bias(x, separate = TRUE, ...)

# S4 method for class 'SCAN2'
plot_gc_bias(x, separate = TRUE, ...)

# S4 method for class 'summary.SCAN2'
plot_gc_bias(x, separate = TRUE, ...)

# S4 method for class 'list'
plot_gc_bias(x, separate = FALSE, ...)

helper_plot_gc_bias(
  gc.bias,
  binned.counts,
  separate = FALSE,
  max.nrow = 3,
  ...
)
```

## Arguments

- x:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  or
  [summary.SCAN2](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)
  object, or a non-empty list whose elements are all `SCAN2` or all
  `summary.SCAN2` objects.

- separate:

  If `TRUE`, one panel per cell with the binned data; if `FALSE`,
  overlaid bias curves only.

- ...:

  Passed to
  [`graphics::smoothScatter()`](https://rdrr.io/r/graphics/smoothScatter.html)
  or [`graphics::matplot()`](https://rdrr.io/r/graphics/matplot.html).

- gc.bias:

  A matrix from
  [`gc_bias()`](https://jluquette.github.io/r-scan2/reference/gc_bias.md):
  GC fraction, then one column per cell.

- binned.counts:

  A matrix from `binned_counts(x, type="ratio", along="gc")`, with the
  same columns.

- max.nrow:

  Maximum number of panels per column with `separate=TRUE`.

## Value

Called to draw a plot; the return value is not meaningful.

## Details

With `separate=TRUE`, each cell gets its own panel: a smoothed scatter
of log2 read count ratio per GC fraction (from
`binned_counts(x, type="ratio", along="gc")`, floored at -6), with the
bias curve in red and shared axes. With `separate=FALSE`, only the bias
curves are drawn, overlaid in one panel. Single objects default to
`separate=TRUE` and lists to `separate=FALSE`.

A [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
object computes the binned counts on the fly; a
[summary.SCAN2](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)
object stores them. `helper_plot_gc_bias()` plots precomputed matrices.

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
plot_gc_bias(s)

plot_gc_bias(list(s, s))
```
