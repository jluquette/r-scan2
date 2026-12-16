# GC content bias of read depth

Returns the GC bias of a cell's read depth: the log2 correction that GC
normalization applied to the binned read counts, as a function of the
bins' GC content. A flat curve near 0 means little GC bias.
[`plot_gc_bias()`](https://jluquette.github.io/r-scan2/reference/plot_gc_bias.md)
plots it.

## Usage

``` r
gc_bias(x)

# S4 method for class 'SCAN2'
gc_bias(x)

# S4 method for class 'summary.SCAN2'
gc_bias(x)

helper_gc_bias(bc, single.cell)

# S4 method for class 'list'
gc_bias(x)
```

## Arguments

- x:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object, a
  [summary.SCAN2](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)
  object, or a non-empty list whose elements are all `SCAN2` or all
  `summary.SCAN2` objects.

- bc:

  A binned count table with columns `GC`, `ratio` and `ratio.gcnorm`,
  such as `summarize_binned_counts(x)$sc`.

- single.cell:

  The single cell ID, used as the column name.

## Value

A two-column matrix: `gc` (GC fraction) and the mean log2 correction
(column named by the single cell ID). For a list of objects, one
correction column per object.

## Details

The single cell's binned counts are collapsed 100-fold and GC corrected
(see
[`summarize_binned_counts()`](https://jluquette.github.io/r-scan2/reference/summarize_gatk.md)).
For each bin, the correction is `log2(ratio) - log2(ratio.gcnorm)`. Bins
are grouped by GC fraction rounded to 0.001 and the correction is
averaged in each group. A group followed by a gap of 0.05 or more in GC
fraction is dropped as an outlier.

For a
[SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
object the binned counts are collapsed, corrected and segmented on the
fly, which takes some time; a
[summary.SCAN2](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)
object stores them.

`helper_gc_bias()` does this on a binned count table.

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
head(gc_bias(s))
#>         gc        h25
#> [1,] 0.375 -0.8961185
#> [2,] 0.376 -0.8638826
#> [3,] 0.382 -0.7384608
#> [4,] 0.383 -0.7271935
#> [5,] 0.384 -0.6989432
#> [6,] 0.385 -0.6675311
```
