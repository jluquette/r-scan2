# Multi-nucleotide variants from adjacent SNV calls

Finds runs of SNV calls at adjacent positions and reports each run as
one multi-nucleotide variant (MNV), or a dinucleotide variant (DNV) when
it is 2 bp long. Adjacent bases have similar statistics, so they are
likely to be called together.

## Usage

``` r
mnv(x, max.read.diff = 2)

helper_combine_mnv(tab)

# S4 method for class 'SCAN2'
mnv(x, max.read.diff = 2)

# S4 method for class 'summary.SCAN2'
mnv(x, max.read.diff = 2)

# S4 method for class 'list'
mnv(x, max.read.diff = 2)

helper_mnv(
  tab,
  max.read.diff = 2,
  return.rowids = FALSE,
  nearest.by.sample = "sample" %in% colnames(tab)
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

- max.read.diff:

  Maximum range of alt read counts, and of ref read counts, among the
  SNVs of one MNV.

- tab:

  A data.table of calls with columns `chr`, `pos`, `refnt`, `altnt`,
  `muttype`, `mutsig`, `scalt` and `scref`. For `helper_mnv()`, SNVs
  only, sorted by position.

- return.rowids:

  If `TRUE`, also return the rows of `tab` that were merged into MNVs.

- nearest.by.sample:

  If `TRUE`, only SNVs of the same sample can form an MNV. By default
  `TRUE` when `tab` has a `sample` column.

## Value

For `mnv()` and `helper_mnv()`, a data.table with one row per MNV and
the columns of `tab`; 0 rows if there are none. With
`return.rowids=TRUE`, a list with elements `rowids` (row numbers of
`tab` merged into MNVs) and `tab` (the MNV table). For
`helper_combine_mnv()`, `tab` with merged SNVs replaced by MNV rows,
sorted by position.

## Details

This is a crude MNV caller. A real one would check that the SNVs are on
the same reads (the same haplotype). Instead, the SNVs in a run must
have similar read support: the range of their alt read counts and the
range of their ref read counts must both be at most `max.read.diff`.
Each MNV row keeps the statistics of the run's first SNV, with `refnt`
and `altnt` joined, `muttype` set to `"mnv"` or `"dnv"` and `mutsig` set
to `"REF>ALT"`.

`mnv()` uses the VAF-based SNV calls
([`passing()`](https://jluquette.github.io/r-scan2/reference/passing.md));
for a list of objects, each object is processed separately and the
results stacked. `helper_mnv()` works on any table of SNVs, for example
calls from several cells. `helper_combine_mnv()` replaces the SNVs that
form an MNV in a table of calls by the MNV rows, keeping indels and
other SNVs; it is used by `passing(combine.mnv=TRUE)`.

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
print(mnv(s))   # no calls in the small example region
#> Empty data.table (0 rows and 83 cols): sample,chr,pos,dbsnp,refnt,altnt...

# The helpers on a toy table of SNV calls: two adjacent pairs
calls <- data.table::data.table(chr=c("1", "1", "1", "2", "2"),
    pos=c(100L, 101L, 500L, 100L, 101L),
    refnt=c("A", "C", "T", "C", "G"), altnt=c("G", "T", "C", "A", "T"),
    muttype="snv", mutsig=NA_character_,
    scalt=c(5L, 5L, 4L, 7L, 7L), scref=c(5L, 6L, 6L, 3L, 3L))
print(helper_mnv(calls))
#>       chr   pos  refnt  altnt muttype mutsig scalt scref
#>    <char> <int> <char> <char>  <char> <char> <int> <int>
#> 1:      1   100     AC     GT     dnv  AC>GT     5     5
#> 2:      2   100     CG     AT     dnv  CG>AT     7     3
helper_combine_mnv(calls)
#>       chr   pos  refnt  altnt muttype mutsig scalt scref
#>    <char> <int> <char> <char>  <char> <char> <int> <int>
#> 1:      1   100     AC     GT     dnv  AC>GT     5     5
#> 2:      1   500      T      C     snv   <NA>     4     6
#> 3:      2   100     CG     AT     dnv  CG>AT     7     3
```
