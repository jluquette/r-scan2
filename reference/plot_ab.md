# Legacy SCAN-SNV diagnostic plots

Plots kept from SCAN-SNV, the predecessor of SCAN2, for the allele
balance (AB) model at one site and for the FDR control heuristic.
`plot_ab()` plots the mutation and error models at one site against
depth, and the false positive rate (alpha) versus power (beta) curve.
`plot_fcontrol()` compares the VAF distributions of germline and somatic
candidate sites, then shows the estimated true and artifact counts per
VAF bin for each assumed number of true mutations. `plot_fdr()` shows,
for several depths, the FDR, alpha and power reached at each VAF bin
when the target FDR is applied.

## Usage

``` r
plot_ab(ab)

plot_fcontrol(fc)

plot_fdr(fc, dps = c(10, 20, 30, 60, 100, 200), target.fdr = 0.1, div = 2)
```

## Arguments

- ab:

  A list with `td` (a data frame with columns `dp`, `mut`, `err1` and
  `err2`), `alphas` and `betas`, as made by SCAN-SNV.

- fc:

  The result of
  [`fcontrol()`](https://jluquette.github.io/r-scan2/reference/fcontrol.md):
  a list with `binmids`, `g` (germline VAF counts), `s` (somatic
  candidate VAF counts) and `pops` (one matrix of true and artifact
  counts per bin for each assumed population).

- dps:

  Depths at which to compute the FDR curves.

- target.fdr:

  Target FDR.

- div:

  Passed to `match.fdr()`.

## Value

Called to draw a plot; the return value is not meaningful.

## Details

These are not used by the SCAN2 pipeline. `plot_ab()` expects a SCAN-SNV
per-site object that SCAN2 no longer creates. `plot_fdr()` calls
`match.fdr()`, which no longer exists, so it currently fails.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other plotting:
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
[`plot_sensitivity_covs()`](https://jluquette.github.io/r-scan2/reference/plot_sensitivity_covs.md),
[`plot_shared()`](https://jluquette.github.io/r-scan2/reference/plot_shared.md),
[`plot_target_fdr_effect()`](https://jluquette.github.io/r-scan2/reference/plot_target_fdr_effect.md)

## Examples

``` r
s <- example_scan2(summary=TRUE)
d <- dat(s)
fc <- fcontrol(germ.df=d[training.site == TRUE & muttype == "snv"],
    som.df=d[somatic.candidate == TRUE & muttype == "snv"], bins=10)
#> fcontrol: dp=35, max.s=17 (17), n.subpops=17, min=0, max=2
plot_fcontrol(fc)

if (FALSE) { # \dontrun{
# Needs a SCAN-SNV per-site AB object
plot_ab(ab)
# Fails: match.fdr() is not defined in scan2
plot_fdr(fc)
} # }
```
