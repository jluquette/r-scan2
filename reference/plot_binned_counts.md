# Plot binned read depth and copy number along the genome

Plots a cell's read depth in large, variable-width bins along the genome
(typically 100 kb for output from the SCAN2 pipeline; see
[`binned_counts()`](https://jluquette.github.io/r-scan2/reference/binned_counts.md)),
chromosome by chromosome, with the segmented integer copy number in red.
These plots are meant to judge amplification quality, not to call
somatic copy number changes.

## Usage

``` r
plot_binned_counts(
  x,
  type = c("cnv", "count", "ratio", "ratio.gcnorm"),
  max.nrow = 7
)

# S4 method for class 'SCAN2'
plot_binned_counts(
  x,
  type = c("cnv", "count", "ratio", "ratio.gcnorm"),
  max.nrow = 7
)

# S4 method for class 'summary.SCAN2'
plot_binned_counts(
  x,
  type = c("cnv", "count", "ratio", "ratio.gcnorm"),
  max.nrow = 7
)

# S4 method for class 'list'
plot_binned_counts(
  x,
  type = c("cnv", "count", "ratio", "ratio.gcnorm"),
  max.nrow = 7
)

helper_plot_binned_counts(
  binned.counts,
  sample.name,
  ylim,
  ylab,
  type = c("cnv", "count", "ratio", "ratio.gcnorm"),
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

- type:

  `"cnv"`, `"count"`, `"ratio"` or `"ratio.gcnorm"`; see Details.

- max.nrow:

  Maximum number of panels per column for a list.

- binned.counts:

  A binned count table with columns `chr`, the column for `type`
  (`garvin.ratio.gcnorm.ploidy` for `"cnv"`) and optionally
  `garvin.seg.integer`, such as `summarize_binned_counts(x)$sc`.

- sample.name:

  Label shown in the top left.

- ylim, ylab:

  y-axis limits and label; defaults depend on `type`.

- ...:

  Passed to
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html).

## Value

Called to draw a plot; the return value is not meaningful.

## Details

`type` picks what is plotted (see
[`binned_counts()`](https://jluquette.github.io/r-scan2/reference/binned_counts.md)):

- `"cnv"` (default): approximate copy number, y axis 0 to 6.

- `"ratio"` or `"ratio.gcnorm"`: log2 of the read depth ratio, before or
  after GC correction, y axis from -log2(3) to log2(3) (copy number
  about 0 to 6); the copy number line is shown as log2(copy number / 2).

- `"count"`: raw read counts, y axis from 0 to the 99th percentile; no
  copy number line.

Chromosomes alternate black and grey. Points outside the y range are
drawn at its edge as open circles. For a list, one panel per cell, in
columns of at most `max.nrow` panels. The `type` default of the methods
is `"cnv"`.

A [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
object collapses, corrects and segments the bins on the fly; a
[summary.SCAN2](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)
object stores them. `helper_plot_binned_counts()` plots one binned count
table.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other plotting:
[`plot_ab()`](https://jluquette.github.io/r-scan2/reference/plot_ab.md),
[`plot_ab_distn()`](https://jluquette.github.io/r-scan2/reference/plot_ab_distn.md),
[`plot_abmodel_cov()`](https://jluquette.github.io/r-scan2/reference/plot_abmodel_cov.md),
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
plot_binned_counts(s)

plot_binned_counts(s, type="ratio.gcnorm")

plot_binned_counts(list(s, s), type="count")
```
