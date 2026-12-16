# Plot predicted against measured somatic sensitivity

Checks the spatial sensitivity model: for SNVs and indels, plots the
fraction of germline heterozygous training sites actually called
(measured sensitivity) against the sensitivity the model predicted from
local covariates. Points near the diagonal mean the model predicts well.

## Usage

``` r
plot_sensitivity(object, min.tiles = 150)

# S4 method for class 'SCAN2'
plot_sensitivity(object, min.tiles = 150)

# S4 method for class 'summary.SCAN2'
plot_sensitivity(object, min.tiles = 150)

helper_plot_sensitivity(maj, min, main, min.tiles = 150)
```

## Arguments

- object:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  or
  [summary.SCAN2](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)
  object with spatial sensitivity computed.

- min.tiles:

  Minimum number of tiles for a group to be plotted.

- maj, min:

  Assessment tables for the major and minor allele, with columns `pred`,
  `sens` and `n` (number of tiles), from
  [`assess_predicted_somatic_sensitivity()`](https://jluquette.github.io/r-scan2/reference/select_muttype_and_alleletype.md).

- main:

  Panel title.

## Value

Called to draw a plot; the return value is not meaningful.

## Details

Genomic windows (tiles, 1 kb by default) are grouped by predicted
sensitivity, as in
[`assess_predicted_somatic_sensitivity()`](https://jluquette.github.io/r-scan2/reference/select_muttype_and_alleletype.md).
Black is the major (more amplified) allele and red the minor allele.
Only groups with at least `min.tiles` tiles are drawn: with about one
germline het SNP per 1.5 kb in humans, 150 tiles of 1 kb hold roughly
100 hSNPs.

A [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
object recomputes the assessment; a
[summary.SCAN2](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)
object uses the stored one. `helper_plot_sensitivity()` draws one panel
from two assessment tables.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

[`plot_sensitivity_covs()`](https://jluquette.github.io/r-scan2/reference/plot_sensitivity_covs.md)
for sensitivity along each covariate.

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
[`plot_sbs96()`](https://jluquette.github.io/r-scan2/reference/plot_sbs96.md),
[`plot_sensitivity_covs()`](https://jluquette.github.io/r-scan2/reference/plot_sensitivity_covs.md),
[`plot_shared()`](https://jluquette.github.io/r-scan2/reference/plot_shared.md),
[`plot_target_fdr_effect()`](https://jluquette.github.io/r-scan2/reference/plot_target_fdr_effect.md)

## Examples

``` r
s <- example_scan2(summary=TRUE)
# The tiny example region has few tiles, so lower min.tiles
plot_sensitivity(s, min.tiles=10)
```
