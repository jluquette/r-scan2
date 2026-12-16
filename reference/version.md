# Package and pipeline versions that made a SCAN2 object

Returns the version of the scan2 R package and of the SCAN2 pipeline
that made an object, so you can tell which software produced a result.

## Usage

``` r
version(x)

# S4 method for class 'SCAN2'
version(x)

# S4 method for class 'summary.SCAN2'
version(x)

# S4 method for class 'list'
version(x)
```

## Arguments

- x:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object, a
  [summary.SCAN2](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)
  object, or a non-empty list whose elements are all `SCAN2` or all
  `summary.SCAN2` objects.

## Value

A list with elements `package.version` (character) and
`pipeline.version` (a character vector with elements `version`,
`buildnum` and `githash`; `NA` when the object was not made by the
pipeline). For a list of objects, a list of such lists named by single
cell ID.

## Details

When scan2 is attached, this generic masks the `version` object of base
R (the same as [R.version](https://rdrr.io/r/base/Version.html)); use
[`base::version`](https://rdrr.io/r/base/Version.html) or `R.version`
for that.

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
[`mean_coverage()`](https://jluquette.github.io/r-scan2/reference/mean_coverage.md),
[`mnv()`](https://jluquette.github.io/r-scan2/reference/mnv.md),
[`mutburden()`](https://jluquette.github.io/r-scan2/reference/mutburden.md),
[`mutsig()`](https://jluquette.github.io/r-scan2/reference/mutsig.md),
[`name()`](https://jluquette.github.io/r-scan2/reference/name.md),
[`passing()`](https://jluquette.github.io/r-scan2/reference/passing.md),
[`rescue_candidates()`](https://jluquette.github.io/r-scan2/reference/rescue_candidates.md),
[`shared()`](https://jluquette.github.io/r-scan2/reference/shared.md),
[`target_fdr()`](https://jluquette.github.io/r-scan2/reference/target_fdr.md),
[`training()`](https://jluquette.github.io/r-scan2/reference/training.md)

## Examples

``` r
s <- example_scan2(summary=TRUE)
version(s)
#> $package.version
#> [1] "2.0.0.9000-"
#> attr(,"source")
#> [1] "package_metadata"
#> 
#> $pipeline.version
#>  version buildnum  githash 
#>       NA       NA       NA 
#> 
```
