# Correct binned read counts for GC bias

Normalizes each bin's read count to the median bin and removes the trend
of read depth with GC content. The corrected ratios are the basis of
copy number segmentation and MAPD.

## Usage

``` r
gc_correct(binned.counts)
```

## Arguments

- binned.counts:

  A
  [data.table::data.table](https://rdrr.io/pkg/data.table/man/data.table.html)
  of binned counts with columns `count` and `GC`, as from
  [`read_binned_counts()`](https://jluquette.github.io/r-scan2/reference/read_binned_counts.md).
  It is modified by reference.

## Value

`binned.counts`, with the columns `ratio` (count relative to the median)
and `ratio.gcnorm` (GC-corrected ratio) added by reference.

## Details

Bins should hold equal numbers of mappable bases, and reads should be
filtered with the same mappability definition (e.g. mapping quality 60).
A pseudocount of 1 is added before computing `ratio`, the count relative
to the median bin. A lowess curve (`f=0.05`, much less smoothing than
the default, as in Baslan et al. 2012) of `log2(ratio)` against `GC` is
the expected log ratio; the corrected ratio is `ratio` divided by its
expected value.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other copy number (binned counts):
[`collapse_binned_counts()`](https://jluquette.github.io/r-scan2/reference/collapse_binned_counts.md),
[`compute_mapd()`](https://jluquette.github.io/r-scan2/reference/compute_mapd.md),
[`mimic_ginkgo()`](https://jluquette.github.io/r-scan2/reference/mimic_ginkgo.md),
[`process_binned_counts()`](https://jluquette.github.io/r-scan2/reference/process_binned_counts.md),
[`read_binned_counts()`](https://jluquette.github.io/r-scan2/reference/read_binned_counts.md),
[`segment_cbs()`](https://jluquette.github.io/r-scan2/reference/segment_cbs.md)

## Examples

``` r
x <- example_scan2()
# copy() so that the object's own table is not modified
bc <- gc_correct(data.table::copy(x@binned.counts$sc))
#> Warning: collapsing to unique 'x' values
head(bc)
#>       chr    start      end count       GC      ratio ratio.gcnorm
#>    <char>    <int>    <int> <int>    <num>      <num>        <num>
#> 1:     22        0 16199761  1006 0.003882 17.6666667  134.7503306
#> 2:     22 16199761 16300002   465 0.428537  8.1754386    8.4899180
#> 3:     22 16300002 16343859   305 0.422966  5.3684211    5.7002226
#> 4:     22 16343859 16345144    24 0.361089  0.4385965    0.5585906
#> 5:     22 16345144 16347152    36 0.326693  0.6491228    0.8531979
#> 6:     22 16347152 16349466    68 0.345722  1.2105263    1.5485564
```
