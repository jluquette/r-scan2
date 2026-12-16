# Number of base pairs with enough depth to call mutations

Counts the genome positions where the single cell and the bulk both have
enough read depth for SNV calling and for indel calling, and the
positions covered by the bulk at all. Use it to report how much of the
genome was analyzed, or as the denominator of a per-base-pair rate.

## Usage

``` r
analyzable_basepairs(x, include.sex.chroms = FALSE)

# S4 method for class 'SCAN2'
analyzable_basepairs(x, include.sex.chroms = FALSE)

# S4 method for class 'summary.SCAN2'
analyzable_basepairs(x, include.sex.chroms = FALSE)

# S4 method for class 'list'
analyzable_basepairs(x, include.sex.chroms = FALSE)

helper_analyzable_basepairs(dptab, sfps)
```

## Arguments

- x:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object, a
  [summary.SCAN2](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)
  object, or a non-empty list of either.

- include.sex.chroms:

  If `TRUE`, include the sex chromosomes. By default only autosomes are
  counted.

- dptab:

  A depth table as returned by
  [`dptab()`](https://jluquette.github.io/r-scan2/reference/dptab.md):
  rows are single cell depth, columns bulk depth, both starting at 0.

- sfps:

  Static filter parameters: a list with elements `snv` and `indel`, each
  a list with `min.sc.dp` and `min.bulk.dp`.

## Value

A named numeric vector with elements `snv`, `indel` and
`bulk.accessible` (base pairs). For a list of objects, a matrix with one
row per object, named by single cell ID. Warns when `min.sc.dp` is 0,
because then the analyzable base pairs can exceed the bulk accessible
ones.

## Details

The counts come from
[`dptab()`](https://jluquette.github.io/r-scan2/reference/dptab.md). A
position is analyzable for SNVs when its single cell depth is at least
`min.sc.dp` and its bulk depth at least `min.bulk.dp` from the SNV
static filter parameters; likewise for indels. `bulk.accessible` counts
positions with bulk depth above 0. Positions with no bulk coverage are
mostly unassayable (for example unassembled regions), so they are left
out to give a breadth of coverage of the assayable genome.

`helper_analyzable_basepairs()` does the counting on a depth table and a
list of static filter parameters.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other scan2 object data access:
[`ab_distn()`](https://jluquette.github.io/r-scan2/reference/ab_distn.md),
[`ab_fits()`](https://jluquette.github.io/r-scan2/reference/ab_fits.md),
[`abmodel_cov()`](https://jluquette.github.io/r-scan2/reference/abmodel_cov.md),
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
analyzable_basepairs(s)
#>             snv           indel bulk.accessible 
#>         1812715         1812715         1987073 
analyzable_basepairs(list(s, s))
#>         snv   indel bulk.accessible
#> h25 1812715 1812715         1987073
#> h25 1812715 1812715         1987073

# The helper on a toy 5x5 depth table
helper_analyzable_basepairs(dptab=matrix(1, 5, 5),
    sfps=list(snv=list(min.sc.dp=2, min.bulk.dp=1),
              indel=list(min.sc.dp=3, min.bulk.dp=1)))
#>             snv           indel bulk.accessible 
#>              12               8              20 
```
