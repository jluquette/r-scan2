# Plot allele balance correlation against distance

Plots how strongly the VAFs of two germline heterozygous SNPs (hSNPs)
are correlated as a function of the distance between them. This is the
covariance that the allele balance model uses, and the plot checks how
well the fitted model matches the data.

## Usage

``` r
plot_abmodel_cov(x, ...)

# S4 method for class 'SCAN2'
plot_abmodel_cov(x, ...)

# S4 method for class 'summary.SCAN2'
plot_abmodel_cov(x, ...)

# S4 method for class 'list'
plot_abmodel_cov(x, ...)

helper_plot_abmodel_cov(approx, ...)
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
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html) or,
  for a list, to
  [`graphics::matplot()`](https://rdrr.io/r/graphics/matplot.html).

- approx:

  A matrix with columns `dist`, `neighbor`, `neighbor.corrected` and
  `fit`, from `abmodel_cov(x, type="all")`.

## Value

Called to draw a plot; the return value is not meaningful.

## Details

For one object, three curves are drawn (see
[`abmodel_cov()`](https://jluquette.github.io/r-scan2/reference/abmodel_cov.md)):
the approximation from neighboring hSNPs, the same corrected, and the
fitted model averaged over chromosomes (red). Dotted vertical lines mark
150 and 300 bp. For a list of objects, only the fitted curve of each
object is drawn, to avoid clutter. A full
[SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
object computes the neighbor correlations on the fly, which takes
several seconds; a summary stores them.

`helper_plot_abmodel_cov()` plots a matrix from
`abmodel_cov(type="all")`.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other plotting:
[`plot_ab()`](https://jluquette.github.io/r-scan2/reference/plot_ab.md),
[`plot_ab_distn()`](https://jluquette.github.io/r-scan2/reference/plot_ab_distn.md),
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
plot_abmodel_cov(s)

plot_abmodel_cov(list(s, s))
```
