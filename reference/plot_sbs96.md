# Plot SBS96 and ID83 mutation spectra

Bar plots of SNV (SBS96) or indel (ID83) mutation spectra, one panel per
sample, colored by mutation type in the usual COSMIC style. Use them to
look at the mutational signature of a cell's calls or of any set of
mutations.

## Usage

``` r
plot_sbs96(
  x,
  eps = 0,
  fraction = FALSE,
  show.types = FALSE,
  show.detailed.types = FALSE,
  title = NULL,
  title.cex = 1,
  max.nrow = 8,
  uniform.y.axis = TRUE,
  ...
)

plot_id83(
  x,
  eps = 0,
  fraction = FALSE,
  show.types = FALSE,
  show.detailed.types = FALSE,
  title = NULL,
  title.cex = 1,
  max.nrow = 8,
  uniform.y.axis = TRUE,
  ...
)

prehelper_plot_mutsig(x, factor.fn, eps = 0, fraction = FALSE)

helper_plot_mutsig(
  spectrum,
  colors,
  ylim,
  mode = c("sbs96", "id83"),
  axis.cex = 0.7,
  show.types = FALSE,
  show.detailed.types = FALSE,
  max.nrow = 8,
  title = NULL,
  title.cex = 1,
  uniform.y.axis = TRUE,
  ...
)

helper_plot_mutsig_one(
  spectrum,
  colors,
  ylim,
  mar,
  title = NULL,
  title.cex = 1,
  mode = c("sbs96", "id83"),
  axis.cex = 0.7,
  show.types = FALSE,
  show.detailed.types = FALSE,
  ...
)
```

## Arguments

- x:

  Mutations to plot; see Details.

- eps:

  Count added to every channel before conversion to fractions. Ignored
  when `fraction=FALSE`.

- fraction:

  If `TRUE`, plot fractions that sum to 1 instead of counts.

- show.types:

  If `TRUE`, label the mutation types (C\>A, ...; or del C, ins 2, ...)
  above the bars.

- show.detailed.types:

  If `TRUE`, label every channel on the x axis (the trinucleotide
  context for SBS96, the full channel name for ID83).

- title:

  Text shown in the top left of every panel. `NULL` uses the sample
  name.

- title.cex:

  Text size of the title.

- max.nrow:

  Maximum number of panels per column when plotting several samples.

- uniform.y.axis:

  If `TRUE`, all panels share one y axis; otherwise each panel is scaled
  to its own maximum.

- ...:

  Further arguments passed to
  [`graphics::barplot()`](https://rdrr.io/r/graphics/barplot.html).

- factor.fn:

  [`sbs96()`](https://jluquette.github.io/r-scan2/reference/sbs96.md) or
  [`id83()`](https://jluquette.github.io/r-scan2/reference/sbs96.md):
  the channel type expected when `x` is not a matrix.

- spectrum:

  For `helper_plot_mutsig()`: a spectrum matrix, one row per channel and
  one column per sample. For `helper_plot_mutsig_one()`: one sample's
  spectrum as a named vector.

- colors:

  Bar colors, one per channel.

- ylim:

  y-axis limits. By default from 0 to 1.2 times the largest value,
  leaving room for the title.

- mode:

  `"sbs96"` or `"id83"`.

- axis.cex:

  Text size of the channel labels.

- mar:

  Plot margins, as in
  [`graphics::par()`](https://rdrr.io/r/graphics/par.html).

## Value

Called to draw a plot; the return value is not meaningful.
`prehelper_plot_mutsig()` returns a list with `mode` (`"sbs96"` or
`"id83"`) and `spectrum`, a matrix with one row per channel and one
column per sample.

## Details

`x` can be given in several forms:

- a character vector of channel names, or a factor from
  [`sbs96()`](https://jluquette.github.io/r-scan2/reference/sbs96.md) or
  [`id83()`](https://jluquette.github.io/r-scan2/reference/sbs96.md);

- a
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  or
  [summary.SCAN2](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)
  object, or a list of either (not mixed): the passing calls are
  plotted, via
  [`mutsig()`](https://jluquette.github.io/r-scan2/reference/mutsig.md);

- a spectrum ([base::table](https://rdrr.io/r/base/table.html)), e.g.
  from
  [`as_spectrum()`](https://jluquette.github.io/r-scan2/reference/as_spectrum.md);

- a data.table with a `mutsig` column, such as from
  [`passing()`](https://jluquette.github.io/r-scan2/reference/passing.md);
  if its `sample` column holds a single sample, that name is the panel
  title;

- a numeric matrix with channel names as row names and samples as
  columns, e.g. from
  [`mutsig()`](https://jluquette.github.io/r-scan2/reference/mutsig.md).
  Use this form to plot other subsets of calls.

Several samples are laid out with
[`layout()`](https://rdrr.io/r/graphics/layout.html) in columns of at
most `max.nrow` panels.

`prehelper_plot_mutsig()` converts any of these forms into a spectrum
matrix and detects whether it is SBS96 or ID83. `helper_plot_mutsig()`
lays out and plots a spectrum matrix, and `helper_plot_mutsig_one()`
draws one panel. They are the building blocks of the two plot functions.

A panel title is needed: with `title=NULL` the sample name is used, and
if none is found (character, factor or table input) the plot stops with
an error. Give `title` in that case.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

[`plot_mutsig_rescue()`](https://jluquette.github.io/r-scan2/reference/plot_mutsig_rescue.md)
for an overview of signature-based rescue.

Other plotting:
[`plot_ab()`](https://jluquette.github.io/r-scan2/reference/plot_ab.md),
[`plot_ab_distn()`](https://jluquette.github.io/r-scan2/reference/plot_ab_distn.md),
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
[`plot_sensitivity()`](https://jluquette.github.io/r-scan2/reference/plot_sensitivity.md),
[`plot_sensitivity_covs()`](https://jluquette.github.io/r-scan2/reference/plot_sensitivity_covs.md),
[`plot_shared()`](https://jluquette.github.io/r-scan2/reference/plot_shared.md),
[`plot_target_fdr_effect()`](https://jluquette.github.io/r-scan2/reference/plot_target_fdr_effect.md)

## Examples

``` r
s <- example_scan2(summary=TRUE)
plot_sbs96(s, show.types=TRUE)

plot_id83(s)


# Any set of channel names; a title is required here
plot_sbs96(c("TCG:C>T", "ACA:C>A", "TCG:C>T"), title="Three SNVs")


# One panel per sample from a matrix
plot_sbs96(mutsig(list(s, s), sigtype="sbs96"))
```
