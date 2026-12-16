# Mutation spectrum of the somatic calls

Counts the VAF-based somatic calls of a cell in the 96 single base
substitution channels (SBS96) or the 83 indel channels (ID83). Use it to
compare spectra between cells or to fit mutation signatures.

## Usage

``` r
mutsig(x, sigtype = c("sbs96", "id83"), eps = 0, fraction = FALSE)

# S4 method for class 'SCAN2'
mutsig(x, sigtype = c("sbs96", "id83"), eps = 0, fraction = FALSE)

# S4 method for class 'summary.SCAN2'
mutsig(x, sigtype = c("sbs96", "id83"), eps = 0, fraction = FALSE)

# S4 method for class 'list'
mutsig(x, sigtype = c("sbs96", "id83"), eps = 0, fraction = FALSE)

helper_mutsig(
  passtab,
  single.cell,
  sigtype = c("sbs96", "id83"),
  eps = 0,
  fraction = FALSE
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

- sigtype:

  `"sbs96"` for SNVs or `"id83"` for indels.

- eps:

  Number added to every channel before conversion to fractions. Ignored
  when `fraction=FALSE`.

- fraction:

  If `TRUE`, return fractions that sum to 1 instead of counts.

- passtab:

  A data.table of calls with columns `muttype` and `mutsig`, such as
  from
  [`passing()`](https://jluquette.github.io/r-scan2/reference/passing.md).

- single.cell:

  The single cell ID, used as the column name.

## Value

A one-column matrix with one row per channel (96 or 83), named by
channel, and the column named by the single cell ID. For a list of
objects, one column per object.

## Details

Only VAF-based calls are used (`passing(x)`), not calls rescued by
signature. SBS96 counts SNVs and ID83 counts indels. Every channel is
reported, including those with 0 calls, in the channel order of
[`sbs96()`](https://jluquette.github.io/r-scan2/reference/sbs96.md) and
[`id83()`](https://jluquette.github.io/r-scan2/reference/sbs96.md).

With `fraction=TRUE` the spectrum is divided by its total, after adding
`eps` to every channel; see
[`as_spectrum()`](https://jluquette.github.io/r-scan2/reference/as_spectrum.md).
When there are no calls, counts (all 0) are returned even with
`fraction=TRUE`.

`helper_mutsig()` does this on a table of calls.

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
head(mutsig(s))
#>         h25
#> ACA:C>A   0
#> ACC:C>A   0
#> ACG:C>A   0
#> ACT:C>A   0
#> CCA:C>A   0
#> CCC:C>A   0
dim(mutsig(list(s, s), sigtype="id83"))
#> [1] 83  2

# The helper on three toy SNV calls
calls <- data.table::data.table(muttype="snv",
    mutsig=c("ACA:C>A", "TCG:C>T", "TCG:C>T"))
sp <- helper_mutsig(calls, single.cell="cell1", fraction=TRUE)
sp[sp > 0, , drop=FALSE]
#>             cell1
#> ACA:C>A 0.3333333
#> TCG:C>T 0.6666667
```
