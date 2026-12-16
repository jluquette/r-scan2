# Distribution of allele balance at germline heterozygous SNPs

Returns a smoothed density of allele balance at the training hSNPs,
either the raw VAF or the allele balance estimated by the model. A
narrow peak at 0.5 means even amplification of the two alleles.
[`plot_ab_distn()`](https://jluquette.github.io/r-scan2/reference/plot_ab_distn.md)
plots it.

## Usage

``` r
ab_distn(x, type = c("af", "ab"))

# S4 method for class 'SCAN2'
ab_distn(x, type = c("af", "ab"))

# S4 method for class 'summary.SCAN2'
ab_distn(x, type = c("af", "ab"))

helper_ab_distn(ab, single.cell, type = c("af", "ab"))

# S4 method for class 'list'
ab_distn(x, type = c("af", "ab"))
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

  `"af"` for the observed VAF or `"ab"` for the model's allele balance
  estimate.

- ab:

  An allele balance summary as made by
  [`summarize_ab_distn()`](https://jluquette.github.io/r-scan2/reference/summarize_gatk.md).

- single.cell:

  The single cell ID, used as the column name.

## Value

A two-column matrix: the grid of 512 values on \[0, 1\] (column named
`af` or `ab`) and the density (column named by the single cell ID). For
a list of objects, the grid and one density column per object.

## Details

Only hSNP training sites are used: indels suffer from reference bias,
which would skew or widen the distribution. With `type="ab"`, the
model's estimate `gp.mu` (on the logit scale) is mapped to \[0, 1\] with
the logistic function. The density is computed by
[`stats::density()`](https://rdrr.io/r/stats/density.html) on \[0, 1\]
with bandwidth `adjust=1/5`, from a binned summary of the values, which
may warn that the bandwidth ignores the weights.

For a
[SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
object the binned summary is computed on the fly by
[`summarize_ab_distn()`](https://jluquette.github.io/r-scan2/reference/summarize_gatk.md),
which prints a message; a
[summary.SCAN2](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)
object stores it.

`helper_ab_distn()` computes the density from a stored summary.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other scan2 object data access:
[`ab_fits()`](https://jluquette.github.io/r-scan2/reference/ab_fits.md),
[`abmodel_cov()`](https://jluquette.github.io/r-scan2/reference/abmodel_cov.md),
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
head(ab_distn(s))
#> Warning: Selecting bandwidth *not* using 'weights'
#>               af      h25
#> [1,] 0.000000000 2.299995
#> [2,] 0.001956947 2.313424
#> [3,] 0.003913894 2.293066
#> [4,] 0.005870841 2.244677
#> [5,] 0.007827789 2.172531
#> [6,] 0.009784736 2.081181
head(ab_distn(list(s, s), type="ab"))
#> Warning: Selecting bandwidth *not* using 'weights'
#> Warning: Selecting bandwidth *not* using 'weights'
#>               ab       h25       h25
#> [1,] 0.000000000 0.7311495 0.7311495
#> [2,] 0.001956947 0.8536136 0.8536136
#> [3,] 0.003913894 0.9841475 0.9841475
#> [4,] 0.005870841 1.1211156 1.1211156
#> [5,] 0.007827789 1.2625724 1.2625724
#> [6,] 0.009784736 1.4063060 1.4063060
```
