# Draw an allele balance estimate with a confidence band

Draws the allele balance (AB) estimated by the Gaussian process model as
a line along genomic position, with a shaded band of `sd.mult` standard
deviations on each side.
[`plot_region()`](https://jluquette.github.io/r-scan2/reference/plot_region.md)
uses it; you can also add it to your own plots.

## Usage

``` r
plot_gp_confidence(
  pos,
  gp.mu,
  gp.sd,
  df,
  sd.mult = 2,
  logspace = FALSE,
  tube.col = rgb(0.9, 0.9, 0.9),
  line.col = "black",
  tube.lty = "solid",
  line.lty = "solid",
  add = TRUE,
  ...
)
```

## Arguments

- pos:

  Genomic positions.

- gp.mu:

  AB model mean at each position, in logit space.

- gp.sd:

  AB model standard deviation at each position.

- df:

  Optional data frame with columns `pos`, `gp.mu` and `gp.sd`; if given,
  it replaces the three arguments above.

- sd.mult:

  Half-width of the band, in standard deviations.

- logspace:

  If `TRUE`, plot in logit space instead of allele fraction.

- tube.col:

  Fill color of the band.

- line.col:

  Color of the AB line and the band's border.

- tube.lty, line.lty:

  Line types of the band border and the AB line.

- add:

  If `TRUE`, draw on the current plot; if `FALSE`, start a new plot with
  the y axis from 0 to 1.

- ...:

  Passed to
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html)
  when `add=FALSE`.

## Value

Called to draw a plot; the return value is not meaningful.

## Details

The AB model works in the normal (logit) space: `gp.mu` and `gp.sd` are
the mean and standard deviation there. The band is computed in that
space and, unless `logspace=TRUE`, mapped to allele fractions in \[0,1\]
with the logistic function. After this transform the band is still a 95%
probability interval (for `sd.mult=2`), but not necessarily the
narrowest one.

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
pos <- seq(1, 1e5, length.out=50)
plot_gp_confidence(pos=pos, gp.mu=sin(pos/2e4), gp.sd=rep(0.4, 50),
    add=FALSE, xlab="Position", ylab="Allele balance")
#> transforming to AF space...
```
