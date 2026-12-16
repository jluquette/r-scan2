# Calling statistics: sensitivity, analyzable genome and estimated FDR

Summarizes a cell's mutation calls: sequencing depth, sensitivity,
analyzable base pairs, number of calls and an estimate of false
positives and FDR for SNVs, indels and DNVs. Use it to report calling
quality across cells.

## Usage

``` r
callstats(x, pdata = passing(x))

# S4 method for class 'SCAN2'
callstats(x, pdata = passing(x))

# S4 method for class 'summary.SCAN2'
callstats(x, pdata = passing(x))

# S4 method for class 'list'
callstats(x, pdata = passing(x))

helper_callstats(
  x,
  pdata = passing(x),
  fpr.per.mb.snv = 0.01313788,
  fpr.per.mb.indel = 0.0007298824
)
```

## Arguments

- x:

  A
  [summary.SCAN2](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)
  object, or a non-empty list of them.

- pdata:

  A table of calls with columns `sample`, `muttype` and `pass`, by
  default `passing(x)`. Rows for other cells are ignored.

- fpr.per.mb.snv, fpr.per.mb.indel:

  False positive SNV and indel calls per million analyzable base pairs.

## Value

A long data.table with columns `sample`, `muttype` (`NA` for
`sequencing.depth`), `variable` and `value`. For a list of objects, the
rows of all objects.

## Details

Only
[summary.SCAN2](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)
objects are supported; a full
[SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
object is an error.

- `sequencing.depth`: mean single cell depth from
  [`mean_coverage()`](https://jluquette.github.io/r-scan2/reference/mean_coverage.md).

- `sens`: the fraction of resampled germline training sites that pass
  calling at the selected target FDR and static filter parameters.

- `analyzable.basepairs` and `fraction.genome.analyzable`: from
  [`analyzable_basepairs()`](https://jluquette.github.io/r-scan2/reference/analyzable_basepairs.md),
  the latter relative to the bulk accessible base pairs.

- `calls`: number of VAF-based calls in `pdata` for this cell.

- `fps`: expected false positives, the analyzable megabases times a
  false positive rate per megabase, at most the number of calls. The
  default rates were estimated in Luquette et al. (2022) from synthetic
  data with known spike-in mutations.

- `fdr`: `fps / calls`, or 0 with no calls.

DNVs reuse the SNV values for analyzable base pairs, `fps` and `fdr`;
their sensitivity is `NA`.

`helper_callstats()` computes the table for one summary object.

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
callstats(s)
#> Warning: Item 2 has 3 rows but longest item has 5; recycled with remainder.
#> Warning: Item 4 has 3 rows but longest item has 5; recycled with remainder.
#> Warning: Item 5 has 3 rows but longest item has 5; recycled with remainder.
#> Warning: Item 6 has 3 rows but longest item has 5; recycled with remainder.
#> Warning: Item 7 has 3 rows but longest item has 5; recycled with remainder.
#> Warning: Item 8 has 3 rows but longest item has 5; recycled with remainder.
#>     sample muttype                   variable        value
#>     <char>  <char>                     <fctr>        <num>
#>  1:    h25    <NA>           sequencing.depth 3.984669e+01
#>  2:    h25     snv                       sens 1.785714e-01
#>  3:    h25   indel                       sens 1.785714e-01
#>  4:    h25     dnv                       sens 0.000000e+00
#>  5:    h25     snv                       sens 0.000000e+00
#>  6:    h25   indel                       sens           NA
#>  7:    h25     snv       analyzable.basepairs 1.812715e+06
#>  8:    h25   indel       analyzable.basepairs 1.812715e+06
#>  9:    h25     dnv       analyzable.basepairs 1.812715e+06
#> 10:    h25     snv       analyzable.basepairs 1.812715e+06
#> 11:    h25   indel       analyzable.basepairs 1.812715e+06
#> 12:    h25     snv fraction.genome.analyzable 9.122539e-01
#> 13:    h25   indel fraction.genome.analyzable 9.122539e-01
#> 14:    h25     dnv fraction.genome.analyzable 9.122539e-01
#> 15:    h25     snv fraction.genome.analyzable 9.122539e-01
#> 16:    h25   indel fraction.genome.analyzable 9.122539e-01
#> 17:    h25     snv                      calls 0.000000e+00
#> 18:    h25   indel                      calls 0.000000e+00
#> 19:    h25     dnv                      calls 0.000000e+00
#> 20:    h25     snv                      calls 0.000000e+00
#> 21:    h25   indel                      calls 0.000000e+00
#> 22:    h25     snv                        fps 0.000000e+00
#> 23:    h25   indel                        fps 0.000000e+00
#> 24:    h25     dnv                        fps 0.000000e+00
#> 25:    h25     snv                        fps 0.000000e+00
#> 26:    h25   indel                        fps 0.000000e+00
#> 27:    h25     snv                        fdr 0.000000e+00
#> 28:    h25   indel                        fdr 0.000000e+00
#> 29:    h25     dnv                        fdr 0.000000e+00
#> 30:    h25     snv                        fdr 0.000000e+00
#> 31:    h25   indel                        fdr 0.000000e+00
#>     sample muttype                   variable        value
#>     <char>  <char>                     <fctr>        <num>
```
