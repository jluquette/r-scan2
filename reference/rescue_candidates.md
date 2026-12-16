# Candidates for rescue by mutation signature

Returns the sites considered for rescue by mutation signature: likely
somatic sites that did not pass VAF-based calling. The sites that were
rescued are included; drop them with `rescue == FALSE` to keep only the
candidates that were not rescued.

## Usage

``` r
rescue_candidates(x, muttype = c("both", "snv", "indel"))

# S4 method for class 'SCAN2'
rescue_candidates(x, muttype = c("both", "snv", "indel"))

# S4 method for class 'summary.SCAN2'
rescue_candidates(x, muttype = c("both", "snv", "indel"))

# S4 method for class 'list'
rescue_candidates(x, muttype = c("both", "snv", "indel"))

helper_rescue_candidates(tab, muttype = c("both", "snv", "indel"))
```

## Arguments

- x:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object, a
  [summary.SCAN2](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)
  object, or a non-empty list whose elements are all `SCAN2` or all
  `summary.SCAN2` objects.

- muttype:

  Which mutation type to return: `"both"`, `"snv"` or `"indel"`.

- tab:

  A data.table of sites with columns `muttype` and `rescue.candidate`.

## Value

A data.table with one row per candidate and a `sample` column. With no
candidates, 0 rows with the same columns.

## Details

Candidates are the sites with `rescue.candidate == TRUE`, set by
[`mutsig_rescue()`](https://jluquette.github.io/r-scan2/reference/mutsig_rescue.md).
For a list of objects, the tables of all objects are stacked.

`helper_rescue_candidates()` does the selection on a plain table.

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
[`mnv()`](https://jluquette.github.io/r-scan2/reference/mnv.md),
[`mutburden()`](https://jluquette.github.io/r-scan2/reference/mutburden.md),
[`mutsig()`](https://jluquette.github.io/r-scan2/reference/mutsig.md),
[`name()`](https://jluquette.github.io/r-scan2/reference/name.md),
[`passing()`](https://jluquette.github.io/r-scan2/reference/passing.md),
[`shared()`](https://jluquette.github.io/r-scan2/reference/shared.md),
[`target_fdr()`](https://jluquette.github.io/r-scan2/reference/target_fdr.md),
[`training()`](https://jluquette.github.io/r-scan2/reference/training.md),
[`version()`](https://jluquette.github.io/r-scan2/reference/version.md)

## Examples

``` r
s <- example_scan2(summary=TRUE)
rc <- rescue_candidates(s, muttype="snv")
nrow(rc)
#> [1] 0
# candidates that were not rescued
rc[rescue == FALSE]
#> Empty data.table (0 rows and 83 cols): sample,chr,pos,dbsnp,refnt,altnt...
```
