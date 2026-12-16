# Merge adjacent bins of a binned count table

Groups consecutive bins into non-overlapping sets of `n.bins` and sums
their read counts, giving a coarser binning. Used to compute copy number
and MAPD at larger bin sizes.

## Usage

``` r
collapse_binned_counts(binned.counts, n.bins)
```

## Arguments

- binned.counts:

  A
  [data.table::data.table](https://rdrr.io/pkg/data.table/man/data.table.html)
  of binned counts with columns `chr`, `start`, `end`, `count` and `GC`,
  as from
  [`read_binned_counts()`](https://jluquette.github.io/r-scan2/reference/read_binned_counts.md),
  sorted by position within each chromosome.

- n.bins:

  Number of bins to merge into one.

## Value

A new
[data.table::data.table](https://rdrr.io/pkg/data.table/man/data.table.html)
with columns `chr`, `start`, `end`, `count` and `GC`. The input is not
modified.

## Details

Bins are grouped within each chromosome only, in table order; the last
group of a chromosome may have fewer than `n.bins` bins. The merged bin
spans from the first bin's start to the last bin's end, and its `GC` is
the mean GC of its bins. Other columns are dropped.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other copy number (binned counts):
[`compute_mapd()`](https://jluquette.github.io/r-scan2/reference/compute_mapd.md),
[`gc_correct()`](https://jluquette.github.io/r-scan2/reference/gc_correct.md),
[`mimic_ginkgo()`](https://jluquette.github.io/r-scan2/reference/mimic_ginkgo.md),
[`process_binned_counts()`](https://jluquette.github.io/r-scan2/reference/process_binned_counts.md),
[`read_binned_counts()`](https://jluquette.github.io/r-scan2/reference/read_binned_counts.md),
[`segment_cbs()`](https://jluquette.github.io/r-scan2/reference/segment_cbs.md)

## Examples

``` r
x <- example_scan2()
nrow(x@binned.counts$sc)
#> [1] 32575
bc10 <- collapse_binned_counts(x@binned.counts$sc, n.bins=10)
head(bc10)
#>       chr    start      end count        GC
#>    <char>    <int>    <int> <int>     <num>
#> 1:     22        0 16380858  2098 0.3541021
#> 2:     22 16380858 16525111   239 0.4084778
#> 3:     22 16525111 16644815   271 0.4399580
#> 4:     22 16644815 16854598   147 0.3210374
#> 5:     22 16854598 16865192    18 0.3453025
#> 6:     22 16865192 16876695   115 0.5262326
```
