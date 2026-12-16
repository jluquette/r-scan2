# Median absolute pairwise difference (MAPD) of binned read depth

MAPD measures how uniformly a single cell was amplified: the median
absolute difference in log2 read depth between neighboring bins. Low
values mean neighboring bins have similar depth (uniform amplification);
high values mean poor amplification. `compute_mapd()` computes it from a
vector of ratios; `compute_mapds()` computes it at a series of bin
sizes.

## Usage

``` r
compute_mapd(ratios)

compute_mapds(
  binned.counts,
  starting.width = 1000,
  nbins.cum = 2,
  nbins.max = 1024
)
```

## Arguments

- ratios:

  Numeric vector of read depth ratios of consecutive bins, e.g. the
  `ratio.gcnorm` column from
  [`gc_correct()`](https://jluquette.github.io/r-scan2/reference/gc_correct.md).

- binned.counts:

  A
  [data.table::data.table](https://rdrr.io/pkg/data.table/man/data.table.html)
  of binned counts as from
  [`read_binned_counts()`](https://jluquette.github.io/r-scan2/reference/read_binned_counts.md).
  N.B. the columns `ratio` and `ratio.gcnorm` are added to it by
  reference.

- starting.width:

  Size label of the original bins; the reported bin size is this times
  the number of merged bins.

- nbins.cum:

  Number of bins merged at each step.

- nbins.max:

  Largest number of original bins merged into one.

## Value

`compute_mapd()`: a single number. `compute_mapds()`: a data.frame with
columns `binsize` and `mapd`, one row per bin size, starting with the
original bins.

## Details

`MAPD = median(abs(log2(r[i]) - log2(r[i+1])))`

where `r[i]` is the ratio of bin `i`. The measure was proposed by
Affymetrix for array CGH data. Because of the log transform, multiplying
all ratios by a constant does not change MAPD, so it can be computed
from GC-corrected ratios without copy number calling.

`compute_mapds()` GC-corrects the bins with
[`gc_correct()`](https://jluquette.github.io/r-scan2/reference/gc_correct.md),
computes MAPD, then repeatedly merges `nbins.cum` adjacent bins with
[`collapse_binned_counts()`](https://jluquette.github.io/r-scan2/reference/collapse_binned_counts.md)
and recomputes it, until merged bins would hold more than `nbins.max`
original bins. Feeding each binning into the next keeps this fast.
[`summary()`](https://rdrr.io/r/base/summary.html) of a
[SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
object reports these values, and also MAPD at 50 merged bins.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other copy number (binned counts):
[`collapse_binned_counts()`](https://jluquette.github.io/r-scan2/reference/collapse_binned_counts.md),
[`gc_correct()`](https://jluquette.github.io/r-scan2/reference/gc_correct.md),
[`mimic_ginkgo()`](https://jluquette.github.io/r-scan2/reference/mimic_ginkgo.md),
[`process_binned_counts()`](https://jluquette.github.io/r-scan2/reference/process_binned_counts.md),
[`read_binned_counts()`](https://jluquette.github.io/r-scan2/reference/read_binned_counts.md),
[`segment_cbs()`](https://jluquette.github.io/r-scan2/reference/segment_cbs.md)

## Examples

``` r
compute_mapd(c(1, 1.1, 0.9, 1.05, 2, 1.9))
#> [1] 0.2223924

x <- example_scan2()
compute_mapds(data.table::copy(x@binned.counts$sc), nbins.max=16)
#> Warning: collapsing to unique 'x' values
#> Warning: collapsing to unique 'x' values
#> Warning: collapsing to unique 'x' values
#> Warning: collapsing to unique 'x' values
#> Warning: collapsing to unique 'x' values
#>   binsize      mapd
#> 1    1000 0.3749520
#> 2    2000 0.4411691
#> 3    4000 0.5312658
#> 4    8000 0.6344588
#> 5   16000 0.7104818
```
