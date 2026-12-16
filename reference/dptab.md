# Joint depth table of the single cell and bulk

Returns the number of genome positions at each combination of single
cell read depth and bulk read depth. This is the depth profile from
which analyzable base pairs
([`analyzable_basepairs()`](https://jluquette.github.io/r-scan2/reference/analyzable_basepairs.md)),
the single cell depth distribution
([`dp_distn()`](https://jluquette.github.io/r-scan2/reference/dp_distn.md))
and mean coverage are computed.

## Usage

``` r
dptab(x, include.sex.chroms = FALSE)

# S4 method for class 'SCAN2'
dptab(x, include.sex.chroms = FALSE)

# S4 method for class 'summary.SCAN2'
dptab(x, include.sex.chroms = FALSE)

# S4 method for class 'list'
dptab(x, include.sex.chroms = FALSE)
```

## Arguments

- x:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  or
  [summary.SCAN2](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)
  object with a depth profile, or a non-empty list of either.

- include.sex.chroms:

  If `TRUE`, add the counts for the sex chromosomes to the autosomal
  table.

## Value

A numeric matrix (a `table` for `SCAN2` objects) of position counts.
When `include.sex.chroms=TRUE` but the object has no sex chromosome
tables, an empty numeric vector. For a list, a list of these named by
cell.

## Details

Rows are single cell depth and columns are bulk depth, both starting at
0; so `dptab(x)[i, j]` counts positions with single cell depth `i-1` and
bulk depth `j-1`. Depths above the maximum set when the profile was made
(`clamp.dp`) are counted in the last row or column.

By default only the autosomal table is returned. The sex chromosome
tables are stored separately and are added when
`include.sex.chroms=TRUE`. Summary objects store the tables compressed;
they are decompressed on access. For a list, the tables are returned in
a named list, one per cell, because their sizes can differ.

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
x <- example_scan2()
tab <- dptab(x)
dim(tab)
#> [1] 501 501
# positions with single cell depth 10-12 and bulk depth 30-32
tab[11:13, 31:33]
#>     V2
#> V1    30  31  32
#>   10 367 416 519
#>   11 387 425 480
#>   12 399 414 573
```
