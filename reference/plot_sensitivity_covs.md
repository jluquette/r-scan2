# Plot somatic sensitivity along each covariate

For each covariate of the spatial sensitivity model, plots measured
sensitivity (at germline het training sites) and predicted sensitivity
against the covariate's value, and below it the share of the genome at
each value. Use it to see which covariates drive sensitivity and where
the model misses.

## Usage

``` r
plot_sensitivity_covs(
  object,
  covs,
  muttype = c("snv", "indel"),
  min.tiles = 150
)

# S4 method for class 'SCAN2'
plot_sensitivity_covs(
  object,
  covs,
  muttype = c("snv", "indel"),
  min.tiles = 150
)

# S4 method for class 'summary.SCAN2'
plot_sensitivity_covs(
  object,
  covs,
  muttype = c("snv", "indel"),
  min.tiles = 150
)

helper_plot_sensitivity_covs(
  tab,
  muttype = c("snv", "indel"),
  covs = unique(tab$cov.name)
)
```

## Arguments

- object:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  or
  [summary.SCAN2](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)
  object with spatial sensitivity computed.

- covs:

  Covariate names, e.g. `"gp.sd"`, `"abs(gp.mu)"` or `"mean.sc.dp"`.
  Optional for summary objects.

- muttype:

  `"snv"` or `"indel"`.

- min.tiles:

  Minimum number of tiles for a bin to be plotted.

- tab:

  A covariate assessment table with columns `cov.name`, `cov`, `n.tiles`
  and the measured and predicted sensitivity columns, such as from
  [`assess_covariate()`](https://jluquette.github.io/r-scan2/reference/assess_covariate.md).

## Value

Called to draw a plot; the return value is not meaningful.

## Details

Tiles are binned by one covariate at a time (see
[`assess_covariate()`](https://jluquette.github.io/r-scan2/reference/assess_covariate.md)).
Points are measured and lines predicted sensitivity; black is the major
allele and red the minor allele. Because each plot bins by one covariate
while the prediction uses all of them, measured and predicted
sensitivity are not expected to agree closely. Bins with fewer than
`min.tiles` tiles are dropped.

A
[summary.SCAN2](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)
object uses its stored assessment and plots all covariates by default. A
[SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
object computes the assessment for `covs`, which must then be given.
`helper_plot_sensitivity_covs()` plots an assessment table.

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
[`plot_mapd()`](https://jluquette.github.io/r-scan2/reference/plot_mapd.md),
[`plot_mutburden()`](https://jluquette.github.io/r-scan2/reference/plot_mutburden.md),
[`plot_mutsig_rescue()`](https://jluquette.github.io/r-scan2/reference/plot_mutsig_rescue.md),
[`plot_region()`](https://jluquette.github.io/r-scan2/reference/plot_region.md),
[`plot_sbs96()`](https://jluquette.github.io/r-scan2/reference/plot_sbs96.md),
[`plot_sensitivity()`](https://jluquette.github.io/r-scan2/reference/plot_sensitivity.md),
[`plot_shared()`](https://jluquette.github.io/r-scan2/reference/plot_shared.md),
[`plot_target_fdr_effect()`](https://jluquette.github.io/r-scan2/reference/plot_target_fdr_effect.md)

## Examples

``` r
s <- example_scan2(summary=TRUE)
plot_sensitivity_covs(s, covs=c("gp.sd", "mean.sc.dp"), min.tiles=10)


x <- example_scan2()
plot_sensitivity_covs(x, covs="gp.sd", muttype="snv", min.tiles=10)
```
