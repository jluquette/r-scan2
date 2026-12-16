# Mean sequencing depth of a single cell and its bulk

Returns the average depth of the single cell and the matched bulk over
the analyzed bases, computed from the joint depth table made by
[`digest_depth_profile()`](https://jluquette.github.io/r-scan2/reference/digest_depth_profile.md).
`helper_mean_coverage()` does the same for any depth table.

## Usage

``` r
mean_coverage(x, include.sex.chroms = FALSE)

# S4 method for class 'SCAN2'
mean_coverage(x, include.sex.chroms = FALSE)

# S4 method for class 'summary.SCAN2'
mean_coverage(x, include.sex.chroms = FALSE)

# S4 method for class 'list'
mean_coverage(x, include.sex.chroms = FALSE)

helper_mean_coverage(x, dptab)
```

## Arguments

- x:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  or
  [summary.SCAN2](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)
  object, or a list of them. Not used by `helper_mean_coverage()`.

- include.sex.chroms:

  If `TRUE`, include the sex chromosomes; by default only autosomes are
  used.

- dptab:

  A depth table: base counts with single cell depths as rows and bulk
  depths as columns, whose row and column names are the depths.

## Value

A named numeric vector with elements `single.cell` and `bulk`. For a
list, a matrix with one row per object.

## Details

Depths above the table's clamp (500 by default) count as the clamp
value, so very deep samples are slightly underestimated. Bases at depth
0 are included in the average.

Methods:

- `SCAN2`: needs the `depth.profile` slot.

- `summary.SCAN2`: uses the depth table stored in the summary.

- `list` of either: one row per object, named by single cell.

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
[`dp_distn()`](https://jluquette.github.io/r-scan2/reference/dp_distn.md),
[`dptab()`](https://jluquette.github.io/r-scan2/reference/dptab.md),
[`gc_bias()`](https://jluquette.github.io/r-scan2/reference/gc_bias.md),
[`mapd()`](https://jluquette.github.io/r-scan2/reference/mapd.md),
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
x <- example_scan2()
mean_coverage(x)
#> single.cell        bulk 
#>    39.84669    45.16959 
s <- example_scan2(summary=TRUE)
mean_coverage(s)
#> single.cell        bulk 
#>    39.84669    45.16959 
mean_coverage(list(s, s))
#>     single.cell     bulk
#> h25    39.84669 45.16959
#> h25    39.84669 45.16959

# From a 3 x 3 depth table: 10 bases at depth 0 in both samples, ...
tab <- matrix(c(10, 5, 0, 20, 1, 1, 0, 2, 3), nrow=3, dimnames=list(0:2, 0:2))
helper_mean_coverage(NULL, tab)
#> single.cell        bulk 
#>   0.3809524   0.7619048 
```
