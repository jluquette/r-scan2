# Somatic mutation burden per genome

Returns a cell's estimated number of somatic SNVs and indels per diploid
genome, computed earlier by
[`compute_mutburden()`](https://jluquette.github.io/r-scan2/reference/compute_mutburden.md).
Nothing is computed here.

## Usage

``` r
mutburden(x, muttype = c("both", "snv", "indel"))

# S4 method for class 'SCAN2'
mutburden(x, muttype = c("both", "snv", "indel"))

# S4 method for class 'summary.SCAN2'
mutburden(x, muttype = c("both", "snv", "indel"))

# S4 method for class 'list'
mutburden(x, muttype = c("both", "snv", "indel"))

helper_mutburden(tab.one.row, suppress, muttype)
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

  Which burden to return: `"both"`, `"snv"` or `"indel"`.

- tab.one.row:

  One row of a burden table from
  [`compute_mutburden()`](https://jluquette.github.io/r-scan2/reference/compute_mutburden.md),
  with columns `burden`, `unsupported.filters` and `reason`.

- suppress:

  A list with logical elements `suppress.all.indels` and
  `suppress.shared.indels`.

## Value

A numeric vector of burdens named by mutation type (`snv`, `indel`). For
a list of objects, a matrix with one row per object, named by single
cell ID.

## Details

The estimate is the one for autosomes computed from calls in the middle
50% of the depth distribution, which avoids bias from sensitivity
differences at very low or very high depth.

The burden is `NA`, with a warning, when the static filter parameters
used are not supported for burden estimation, or, for indels, when indel
calls were suppressed because the cross-sample panel was too small. It
is also `NA` when
[`compute_mutburden()`](https://jluquette.github.io/r-scan2/reference/compute_mutburden.md)
could not estimate it, for example with too few germline sites to
estimate sensitivity.

`helper_mutburden()` applies these checks to one row of a burden table.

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
# NA here: the small example region has too few germline sites
mutburden(s)
#> Warning: indel mutation burden estimates ARE NOT VALID (cross-sample panel insufficiency)!
#>   snv indel 
#>    NA    NA 

# The helper on a toy burden row
helper_mutburden(data.frame(burden=123.4, unsupported.filters=FALSE, reason=""),
    suppress=list(suppress.all.indels=FALSE, suppress.shared.indels=FALSE),
    muttype="snv")
#> [1] 123.4
```
