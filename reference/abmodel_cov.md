# Allele balance correlation between germline sites by distance

Returns how strongly the allele balance at two heterozygous germline
SNPs (hSNPs) is correlated as a function of the distance between them:
the correlation implied by the fitted allele balance model, the
correlation observed between neighboring hSNPs, or both. Use it to check
that the model fit matches the data;
[`plot_abmodel_cov()`](https://jluquette.github.io/r-scan2/reference/plot_abmodel_cov.md)
plots it.

## Usage

``` r
abmodel_cov(x, type = c("fit", "neighbor", "neighbor.corrected", "all"))

# S4 method for class 'SCAN2'
abmodel_cov(x, type = c("fit", "neighbor", "neighbor.corrected", "all"))

# S4 method for class 'summary.SCAN2'
abmodel_cov(x, type = c("fit", "neighbor", "neighbor.corrected", "all"))

# S4 method for class 'list'
abmodel_cov(x, type = c("fit", "neighbor", "neighbor.corrected"))

helper_abmodel_cov(
  ab.params,
  approx,
  single.cell,
  at = 10^seq(1, 5, length.out = 20),
  type = c("fit", "neighbor", "neighbor.corrected", "all"),
  sex.chroms = c()
)
```

## Arguments

- x:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object, a
  [summary.SCAN2](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)
  object, or a non-empty list whose elements are all `SCAN2` or all
  `summary.SCAN2` objects.

- type:

  Which curve to return: `"fit"`, `"neighbor"`, `"neighbor.corrected"`
  or `"all"`.

- ab.params:

  Allele balance model parameters with elements `a`, `b`, `c` and `d`,
  as returned by `ab_fits(x, type="mean")`.

- approx:

  A data.table from
  [`approx_abmodel_covariance()`](https://jluquette.github.io/r-scan2/reference/approx_abmodel_covariance.md)
  with columns `chr`, `bin.max`, `observed.cor` and `corrected.cor`. Its
  bins must match `at`.

- single.cell:

  The single cell ID, used as a column name.

- at:

  Distances (bp) at which to evaluate the fitted curve.

- sex.chroms:

  Chromosome names to exclude from `approx`.

## Value

A data.frame with a `dist` column (bp) and, for a single `type`, one
column named by the single cell ID. For `type="all"`, columns
`neighbor`, `neighbor.corrected` and `fit`. For a list of objects, a
`dist` column and one `fit` column per object.

## Details

Distances are 20 points spaced evenly on a log scale from 10 bp to 100
kb.

- `fit`: the covariance function
  [`K_func()`](https://jluquette.github.io/r-scan2/reference/K_func.md)
  of the Gaussian process at each distance, using the parameters
  averaged over autosomes (`ab_fits(x, type="mean")`), divided by its
  value at distance 0, so that it is a correlation.

- `neighbor`: the mean (over autosomes) observed correlation of phased
  VAFs between adjacent hSNPs, with pairs binned by distance, from
  [`approx_abmodel_covariance()`](https://jluquette.github.io/r-scan2/reference/approx_abmodel_covariance.md).

- `neighbor.corrected`: the same after an approximate correction for the
  binomial sampling noise of read counts, also from
  [`approx_abmodel_covariance()`](https://jluquette.github.io/r-scan2/reference/approx_abmodel_covariance.md).

- `all`: all three.

Sex chromosomes are excluded. For a
[SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
object the neighbor correlations are computed from the object's training
sites, which takes some time; a
[summary.SCAN2](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)
object stores them. The list method always returns `type="fit"` and
ignores `type`.

`helper_abmodel_cov()` builds the table from the averaged parameters and
the neighbor table.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other scan2 object data access:
[`ab_distn()`](https://jluquette.github.io/r-scan2/reference/ab_distn.md),
[`ab_fits()`](https://jluquette.github.io/r-scan2/reference/ab_fits.md),
[`analyzable_basepairs()`](https://jluquette.github.io/r-scan2/reference/analyzable_basepairs.md),
[`binned_counts()`](https://jluquette.github.io/r-scan2/reference/binned_counts.md),
[`callstats()`](https://jluquette.github.io/r-scan2/reference/callstats.md),
[`config()`](https://jluquette.github.io/r-scan2/reference/config.md),
[`dat()`](https://jluquette.github.io/r-scan2/reference/dat.md),
[`dp_distn()`](https://jluquette.github.io/r-scan2/reference/dp_distn.md),
[`dptab()`](https://jluquette.github.io/r-scan2/reference/dptab.md),
[`gc_bias()`](https://jluquette.github.io/r-scan2/reference/gc_bias.md),
[`mapd()`](https://jluquette.github.io/r-scan2/reference/mapd.md),
[`mean_coverage()`](https://jluquette.github.io/r-scan2/reference/mean_coverage.md),
[`mnv()`](https://jluquette.github.io/r-scan2/reference/mnv.md),
[`mutburden()`](https://jluquette.github.io/r-scan2/reference/mutburden.md),
[`mutsig()`](https://jluquette.github.io/r-scan2/reference/mutsig.md),
[`name()`](https://jluquette.github.io/r-scan2/reference/name.md),
[`passing()`](https://jluquette.github.io/r-scan2/reference/passing.md),
[`rescue_candidates()`](https://jluquette.github.io/r-scan2/reference/rescue_candidates.md),
[`shared()`](https://jluquette.github.io/r-scan2/reference/shared.md),
[`target_fdr()`](https://jluquette.github.io/r-scan2/reference/target_fdr.md),
[`training()`](https://jluquette.github.io/r-scan2/reference/training.md),
[`version()`](https://jluquette.github.io/r-scan2/reference/version.md)

## Examples

``` r
s <- example_scan2(summary=TRUE)
abmodel_cov(s, type="all")
#>            dist    neighbor neighbor.corrected          fit
#> 1      10.00000  0.99000000         0.99000000 9.999973e-01
#> 2      16.23777  0.97741869         0.99000000 9.999929e-01
#> 3      26.36651  0.98312974         0.99000000 9.999813e-01
#> 4      42.81332  0.97643962         0.99000000 9.999507e-01
#> 5      69.51928  0.98724544         0.99000000 9.998701e-01
#> 6     112.88379  0.97094708         0.99000000 9.996579e-01
#> 7     183.29807  0.96365673         0.99000000 9.991009e-01
#> 8     297.63514  0.88859637         0.99000000 9.976484e-01
#> 9     483.29302  0.91132614         0.99000000 9.939289e-01
#> 10    784.75997  0.87049111         0.98147055 9.848341e-01
#> 11   1274.27499  0.87801965         0.99000000 9.649381e-01
#> 12   2069.13808  0.83474919         0.93823044 9.299863e-01
#> 13   3359.81829  0.77760190         0.89389102 8.773115e-01
#> 14   5455.59478  0.73550772         0.81316140 7.717212e-01
#> 15   8858.66790  0.75486669         0.85681981 5.513915e-01
#> 16  14384.49888  0.01008473         0.02933293 2.272525e-01
#> 17  23357.21469 -0.62541009        -0.70959251 2.195465e-02
#> 18  37926.90191  0.89935581         0.99000000 4.627780e-05
#> 19  61584.82111         NaN                NaN 4.067143e-12
#> 20 100000.00000         NaN                NaN 1.011256e-30
abmodel_cov(list(s, s))
#>            dist          h25          h25
#> 1      10.00000 9.999973e-01 9.999973e-01
#> 2      16.23777 9.999929e-01 9.999929e-01
#> 3      26.36651 9.999813e-01 9.999813e-01
#> 4      42.81332 9.999507e-01 9.999507e-01
#> 5      69.51928 9.998701e-01 9.998701e-01
#> 6     112.88379 9.996579e-01 9.996579e-01
#> 7     183.29807 9.991009e-01 9.991009e-01
#> 8     297.63514 9.976484e-01 9.976484e-01
#> 9     483.29302 9.939289e-01 9.939289e-01
#> 10    784.75997 9.848341e-01 9.848341e-01
#> 11   1274.27499 9.649381e-01 9.649381e-01
#> 12   2069.13808 9.299863e-01 9.299863e-01
#> 13   3359.81829 8.773115e-01 8.773115e-01
#> 14   5455.59478 7.717212e-01 7.717212e-01
#> 15   8858.66790 5.513915e-01 5.513915e-01
#> 16  14384.49888 2.272525e-01 2.272525e-01
#> 17  23357.21469 2.195465e-02 2.195465e-02
#> 18  37926.90191 4.627780e-05 4.627780e-05
#> 19  61584.82111 4.067143e-12 4.067143e-12
#> 20 100000.00000 1.011256e-30 1.011256e-30
```
