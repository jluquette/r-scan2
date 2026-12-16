# MAPD, a measure of amplification noise

Returns the median absolute pairwise difference (MAPD) of a cell's
binned read counts: the median absolute difference between the log2 read
count ratios of adjacent bins. Lower is more even amplification. It is
given as a curve over bin sizes or as one canonical number.
[`plot_mapd()`](https://jluquette.github.io/r-scan2/reference/plot_mapd.md)
plots the curve.

## Usage

``` r
mapd(x, type = c("curve", "canonical"))

# S4 method for class 'SCAN2'
mapd(x, type = c("curve", "canonical"))

# S4 method for class 'summary.SCAN2'
mapd(x, type = c("curve", "canonical"))

# S4 method for class 'list'
mapd(x, type = c("curve", "canonical"))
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

  `"curve"` for MAPD by bin size or `"canonical"` for one number.

## Value

For `type="curve"`, a data.frame with columns `binsize` (bp) and the
MAPD (named by the single cell ID); for a list, a matrix with a
`binsize` column and one column per object (an error if the bin sizes
differ). For `type="canonical"`, a number named by the single cell ID;
for a list, a named numeric vector.

## Details

Autosomes and sex chromosomes are used. The canonical MAPD collapses the
binned counts 50-fold, corrects them for GC content with
[`gc_correct()`](https://jluquette.github.io/r-scan2/reference/gc_correct.md)
and takes the MAPD of the GC-corrected ratios (see
[`compute_mapd()`](https://jluquette.github.io/r-scan2/reference/compute_mapd.md)).
The curve gives the MAPD at bin sizes that double from the smallest
bins.

For a
[SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
object the MAPDs are computed on the fly by
[`summarize_mapd()`](https://jluquette.github.io/r-scan2/reference/summarize_gatk.md);
a
[summary.SCAN2](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)
object stores them.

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
mapd(s)
#>    binsize        h25
#> 1     1000 0.37495201
#> 2     2000 0.44116906
#> 3     4000 0.53126582
#> 4     8000 0.63445881
#> 5    16000 0.71048181
#> 6    32000 0.75987857
#> 7    64000 0.66797200
#> 8   128000 0.55460264
#> 9   256000 0.43747383
#> 10  512000 0.06142443
#> 11 1024000 0.00000000
mapd(s, type="canonical")
#>       h25 
#> 0.7125224 
mapd(list(s, s), type="canonical")
#>       h25       h25 
#> 0.7125224 0.7125224 
```
