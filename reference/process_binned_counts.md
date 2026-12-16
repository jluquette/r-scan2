# Copy number profile of a single cell

Runs a simple copy number pipeline on the single cell's binned read
counts: optional merging of bins, GC bias correction, circular binary
segmentation and integer copy number assignment as in Ginkgo. It is a
diagnostic of amplification quality, not a CNV caller.

## Usage

``` r
process_binned_counts(object, n.bins = 100)
```

## Arguments

- object:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object with binned counts (see
  [`add_binned_counts()`](https://jluquette.github.io/r-scan2/reference/add_binned_counts.md)).

- n.bins:

  Number of adjacent bins to merge into one before processing. 1 or less
  keeps the original bins.

## Value

Invisibly, a
[data.table::data.table](https://rdrr.io/pkg/data.table/man/data.table.html)
with one row per (merged) bin: the columns of
[`read_binned_counts()`](https://jluquette.github.io/r-scan2/reference/read_binned_counts.md)
plus those added by
[`gc_correct()`](https://jluquette.github.io/r-scan2/reference/gc_correct.md),
[`segment_cbs()`](https://jluquette.github.io/r-scan2/reference/segment_cbs.md)
and
[`mimic_ginkgo()`](https://jluquette.github.io/r-scan2/reference/mimic_ginkgo.md);
the integer copy number of each bin is `garvin.seg.integer`.

## Details

The steps are
[`collapse_binned_counts()`](https://jluquette.github.io/r-scan2/reference/collapse_binned_counts.md)
(when `n.bins > 1`),
[`gc_correct()`](https://jluquette.github.io/r-scan2/reference/gc_correct.md),
[`segment_cbs()`](https://jluquette.github.io/r-scan2/reference/segment_cbs.md)
with the Ginkgo (`"garvin"`) settings and
[`mimic_ginkgo()`](https://jluquette.github.io/r-scan2/reference/mimic_ginkgo.md).
Only autosomes and sex chromosomes are used. The object is not modified.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other copy number (binned counts):
[`collapse_binned_counts()`](https://jluquette.github.io/r-scan2/reference/collapse_binned_counts.md),
[`compute_mapd()`](https://jluquette.github.io/r-scan2/reference/compute_mapd.md),
[`gc_correct()`](https://jluquette.github.io/r-scan2/reference/gc_correct.md),
[`mimic_ginkgo()`](https://jluquette.github.io/r-scan2/reference/mimic_ginkgo.md),
[`read_binned_counts()`](https://jluquette.github.io/r-scan2/reference/read_binned_counts.md),
[`segment_cbs()`](https://jluquette.github.io/r-scan2/reference/segment_cbs.md)

## Examples

``` r
x <- example_scan2()
cn <- process_binned_counts(x, n.bins=10)
#> Warning: collapsing to unique 'x' values
table(cn$garvin.seg.integer)
#> 
#>    0    1    2    3    4    5    6    7    8    9   10   11   12   13   18   19 
#>   16  147  259  716  492 1102  141  162   84   48   36    7   22    4    6   16 
```
