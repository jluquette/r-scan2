# Binned read counts and copy number along the genome

Returns a cell's read counts in large bins along the genome, as raw
counts, ratios to the mean, GC-corrected ratios or copy number
estimates. Use it to look for copy number changes;
[`plot_binned_counts()`](https://jluquette.github.io/r-scan2/reference/plot_binned_counts.md)
plots it.

## Usage

``` r
binned_counts(
  x,
  type = c("cnv", "ratio.gcnorm", "ratio", "count"),
  along = c("pos", "gc")
)

# S4 method for class 'SCAN2'
binned_counts(
  x,
  type = c("cnv", "ratio.gcnorm", "ratio", "count"),
  along = c("pos", "gc")
)

# S4 method for class 'summary.SCAN2'
binned_counts(
  x,
  type = c("cnv", "ratio.gcnorm", "ratio", "count"),
  along = c("pos", "gc")
)

helper_binned_counts(
  tab,
  single.cell,
  type = c("cnv", "ratio.gcnorm", "ratio", "count"),
  along = c("pos", "gc")
)

# S4 method for class 'list'
binned_counts(
  x,
  type = c("cnv", "ratio.gcnorm", "ratio", "count"),
  along = c("pos", "gc")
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

- type:

  Which value to return: `"cnv"`, `"ratio.gcnorm"`, `"ratio"` or
  `"count"`.

- along:

  `"pos"` for one row per bin, or `"gc"` for one row per GC fraction.

- tab:

  A binned count table with columns `chr`, `start`, `end`, `GC` and the
  column for `type`, such as `summarize_binned_counts(x)$sc`.

- single.cell:

  The single cell ID, used as the column name.

## Value

A two-column matrix. With `along="pos"`: `pos`, the bin midpoint, and
the value (column named by the single cell ID); row names are the
chromosomes. With `along="gc"`: `gc` and the mean value. For a list of
objects, one value column per object, with the first object's positions
and row names.

## Details

The single cell's binned counts are collapsed 100-fold, GC corrected and
segmented (see
[`summarize_binned_counts()`](https://jluquette.github.io/r-scan2/reference/summarize_gatk.md)).
The SCAN2 pipeline makes 1 kb input bins, so the collapsed bins are
typically 100 kb. `type` picks the column:

- `"count"`: read count in the bin.

- `"ratio"`: count relative to the mean.

- `"ratio.gcnorm"`: ratio after GC correction.

- `"cnv"`: the GC-corrected ratio multiplied by the cell's estimated
  ploidy, an approximate copy number (column
  `garvin.ratio.gcnorm.ploidy`, see
  [`mimic_ginkgo()`](https://jluquette.github.io/r-scan2/reference/mimic_ginkgo.md)).

With `along="gc"` the values are instead averaged over bins of the same
GC fraction (rounded to 0.001), with the same outlier removal as
[`gc_bias()`](https://jluquette.github.io/r-scan2/reference/gc_bias.md).

For a
[SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
object the counts are collapsed, corrected and segmented on the fly,
which takes some time; a
[summary.SCAN2](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)
object stores them.

`helper_binned_counts()` does this on a binned count table.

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
head(binned_counts(s))
#>         pos      h25
#> 22  8465907 1.999849
#> 22 17013851 1.121396
#> 22 17188151 2.518389
#> 22 17339500 2.739027
#> 22 17449615 1.788401
#> 22 17553436 2.259686
head(binned_counts(s, type="ratio", along="gc"))
#>         gc       h25
#> [1,] 0.375 0.5932591
#> [2,] 0.376 0.4910392
#> [3,] 0.382 0.8208570
#> [4,] 0.383 0.5556457
#> [5,] 0.384 0.6154584
#> [6,] 0.385 0.5291688
```
