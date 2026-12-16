# Distribution of single cell read depth

Returns how many genome positions have each single cell read depth. Use
it to judge coverage and its evenness;
[`plot_dp_distn()`](https://jluquette.github.io/r-scan2/reference/plot_dp_distn.md)
plots it.

## Usage

``` r
dp_distn(x)

# S4 method for class 'SCAN2'
dp_distn(x)

# S4 method for class 'summary.SCAN2'
dp_distn(x)

helper_dp_distn(dp, single.cell)

# S4 method for class 'list'
dp_distn(x)
```

## Arguments

- x:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object, a
  [summary.SCAN2](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)
  object, or a non-empty list whose elements are all `SCAN2` or all
  `summary.SCAN2` objects.

- dp:

  Numeric vector of position counts; element `i` is the count at depth
  `i-1`.

- single.cell:

  The single cell ID, used as the column name.

## Value

A two-column matrix: `dp` (depth from 0) and the number of positions
(column named by the single cell ID). For a list of objects, one count
column per object.

## Details

The counts are the row sums of the autosomal
[`dptab()`](https://jluquette.github.io/r-scan2/reference/dptab.md), so
they include positions at every bulk depth, including those without bulk
coverage. Depths above the maximum of the depth profile are counted in
the last row.

`helper_dp_distn()` builds the matrix from a vector of counts.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other scan2 object data access:
[`ab_distn()`](https://jluquette.github.io/r-scan2/reference/ab_distn.md),
[`ab_fits()`](https://jluquette.github.io/r-scan2/reference/ab_fits.md),
[`abmodel_cov()`](https://jluquette.github.io/r-scan2/reference/abmodel_cov.md),
[`analyzable_basepairs()`](https://jluquette.github.io/r-scan2/reference/analyzable_basepairs.md),
[`binned_counts()`](https://jluquette.github.io/r-scan2/reference/binned_counts.md),
[`callstats()`](https://jluquette.github.io/r-scan2/reference/callstats.md),
[`config()`](https://jluquette.github.io/r-scan2/reference/config.md),
[`dat()`](https://jluquette.github.io/r-scan2/reference/dat.md),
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
d <- dp_distn(s)
d[25:35, ]
#>    dp   h25
#> 24 24 33016
#> 25 25 31013
#> 26 26 30356
#> 27 27 29043
#> 28 28 28541
#> 29 29 28215
#> 30 30 27809
#> 31 31 26957
#> 32 32 26288
#> 33 33 25855
#> 34 34 24707
helper_dp_distn(c(10, 20, 5), single.cell="cell1")
#>      dp cell1
#> [1,]  0    10
#> [2,]  1    20
#> [3,]  2     5
```
