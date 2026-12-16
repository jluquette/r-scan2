# Table of all candidate sites and their metrics

Returns the main table of a SCAN2 object: one row per site, with the
read counts, allele balance estimates, filter results and call status
used to call mutations. Use it to look at any site, not only the calls.

## Usage

``` r
# S4 method for class 'SCAN2'
dat(object, type = c("filtered", "shared"), add.sample.column = TRUE)

# S4 method for class 'summary.SCAN2'
dat(object, type = c("filtered", "shared"), add.sample.column = TRUE)

# S4 method for class 'list'
dat(object, type = c("filtered", "shared"), add.sample.column = TRUE)

helper_dat(
  tab,
  single.cell,
  type = c("filtered", "shared"),
  add.sample.column = TRUE
)
```

## Arguments

- object:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  or
  [summary.SCAN2](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)
  object, or a non-empty list of either.

- type:

  `"filtered"` for all columns, or `"shared"` for the reduced columns
  (and, for summaries, extra sites) described in Details.

- add.sample.column:

  If `TRUE`, add a first column `sample` with the single cell ID. Adding
  it to a large table is slow, so internal code that filters the table
  first turns it off. Not used with `type="shared"`, which always has
  `sample`.

- tab:

  A data.table of sites, such as the `@gatk` slot.

- single.cell:

  The single cell ID for the `sample` column.

## Value

A data.table with one row per site.

## Details

For a
[SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
object this is the whole `@gatk` table, and `type="filtered"` changes
nothing. A
[summary.SCAN2](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)
object keeps only a subset of sites, compressed, and `dat()`
decompresses it, which takes a moment.

`type="shared"` returns fewer columns, enough to look for mutations
shared between cells (see
[`shared()`](https://jluquette.github.io/r-scan2/reference/shared.md)):
`sample`, `chr`, `pos`, `refnt`, `altnt`, `muttype`, `mutsig`, `af`,
`scalt`, `dp`, `abc.pv`, `balt`, `bulk.dp`, `resampled.training.site`,
`pass`, `rescue` and `training.pass`. For a summary object it also adds
the larger set of sites kept for this purpose, without duplicates,
sorted by position.

Before version 2.0 this accessor was called
[`data()`](https://rdrr.io/r/utils/data.html). It was renamed because
that name masked [`utils::data()`](https://rdrr.io/r/utils/data.html).

For a list, the tables of all cells are stacked; the `sample` column
tells them apart. With full SCAN2 objects this table is very large.

`helper_dat()` does the column selection on a plain table.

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
x <- example_scan2()
d <- dat(x)
dim(d)
#> [1] 2450   83
head(d[, .(sample, chr, pos, refnt, altnt, muttype, af, dp, pass)])
#>    sample    chr      pos  refnt  altnt muttype        af    dp   pass
#>    <char> <char>    <int> <char> <char>  <char>     <num> <int> <lgcl>
#> 1:    h25     22 30001447      G      A     snv 0.5000000    24  FALSE
#> 2:    h25     22 30002130      G      A     snv 0.5000000    20  FALSE
#> 3:    h25     22 30002440      T      G     snv 0.3333333    27  FALSE
#> 4:    h25     22 30002602     AT      A   indel 0.5416667    24  FALSE
#> 5:    h25     22 30002603      T      G     snv 0.4583333    24  FALSE
#> 6:    h25     22 30004929      C      T     snv 0.3777778    45  FALSE

s <- example_scan2(summary=TRUE)
head(dat(s, type="shared"))
#>    sample    chr      pos  refnt  altnt muttype    mutsig        af scalt    dp
#>    <char> <char>    <int> <char> <char>  <char>    <char>     <num> <int> <int>
#> 1:    h25     22 30008461      G      A     snv   GCG:C>T 0.5142857    18    35
#> 2:    h25     22 30015375      T  TTTTG   indel 4:Ins:R:5 0.4482759    13    29
#> 3:    h25     22 30015574      T     TG   indel 1:Ins:C:4 0.4716981    25    53
#> 4:    h25     22 30016513     AG      A   indel 1:Del:C:1 0.6086957    28    46
#> 5:    h25     22 30047891      C      G     snv   ACA:C>G 0.2500000     8    32
#> 6:    h25     22 30049432     CA      C   indel 1:Del:T:5 0.8333333     5     6
#>       abc.pv  balt bulk.dp resampled.training.site   pass rescue training.pass
#>        <num> <int>   <int>                  <lgcl> <lgcl> <lgcl>        <lgcl>
#> 1: 0.7949735    22      39                    TRUE  FALSE  FALSE         FALSE
#> 2: 0.8757784    12      26                    TRUE  FALSE  FALSE         FALSE
#> 3: 0.9173255    17      50                    TRUE  FALSE  FALSE         FALSE
#> 4: 0.2454380    27      48                    TRUE  FALSE  FALSE            NA
#> 5: 0.7451763    28      51                    TRUE  FALSE  FALSE         FALSE
#> 6: 0.2540517    10      15                    TRUE  FALSE  FALSE         FALSE
```
