# Germline heterozygous sites used to train the allele balance model

Returns the training sites: germline heterozygous SNPs (hSNPs) and
indels (hIndels) whose phase is known. The allele balance model is
trained on the hSNPs, and resampled training sites are used to estimate
sensitivity.

## Usage

``` r
training(object, muttype = c("both", "snv", "indel"))

# S4 method for class 'SCAN2'
training(object, muttype = c("both", "snv", "indel"))

# S4 method for class 'summary.SCAN2'
training(object, muttype = c("both", "snv", "indel"))

# S4 method for class 'list'
training(object, muttype = c("both", "snv", "indel"))

helper_training(data, muttype = c("both", "snv", "indel"))
```

## Arguments

- object:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  or
  [summary.SCAN2](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)
  object, or a non-empty list of either.

- muttype:

  Which site type to return: `"both"`, `"snv"` or `"indel"`.

- data:

  A data.table of sites with columns `training.site` and `muttype`.

## Value

A data.table with one row per training site, with all columns of
[`dat()`](https://jluquette.github.io/r-scan2/reference/dat.md).

## Details

Training sites are the rows of
[`dat()`](https://jluquette.github.io/r-scan2/reference/dat.md) with
`training.site == TRUE`. Germline indels are marked as training sites
but are not used to fit the allele balance model. For a list, the sites
of all cells are stacked; the `sample` column tells them apart.

`helper_training()` does the selection on a plain table.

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
[`rescue_candidates()`](https://jluquette.github.io/r-scan2/reference/rescue_candidates.md),
[`shared()`](https://jluquette.github.io/r-scan2/reference/shared.md),
[`target_fdr()`](https://jluquette.github.io/r-scan2/reference/target_fdr.md),
[`version()`](https://jluquette.github.io/r-scan2/reference/version.md)

## Examples

``` r
s <- example_scan2(summary=TRUE)
tr <- training(s, muttype="snv")
nrow(tr)
#> [1] 73
head(tr[, .(chr, pos, refnt, altnt, af, phased.gt)])
#>       chr      pos  refnt  altnt        af phased.gt
#>    <char>    <int> <char> <char>     <num>    <char>
#> 1:     22 30008461      G      A 0.5142857       1|0
#> 2:     22 30047891      C      G 0.2500000       1|0
#> 3:     22 30121648      G      A 0.6363636       1|0
#> 4:     22 30186759      C      G 0.7543860       1|0
#> 5:     22 30205636      C      T 0.5161290       0|1
#> 6:     22 30302275      G      A 0.4000000       0|1
```
