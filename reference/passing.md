# Somatic mutation calls

Returns the somatic mutations called in a cell: by default the VAF-based
calls, optionally the calls rescued by mutation signature, or both. This
is the usual way to get the calls out of a SCAN2 object.

## Usage

``` r
passing(
  x,
  muttype = c("both", "snv", "indel"),
  passtype = c("vafbased", "rescued", "any"),
  combine.mnv = FALSE
)

# S4 method for class 'SCAN2'
passing(
  x,
  muttype = c("both", "snv", "indel"),
  passtype = c("vafbased", "rescued", "any"),
  combine.mnv = FALSE
)

# S4 method for class 'summary.SCAN2'
passing(
  x,
  muttype = c("both", "snv", "indel"),
  passtype = c("vafbased", "rescued", "any"),
  combine.mnv = FALSE
)

# S4 method for class 'list'
passing(
  x,
  muttype = c("both", "snv", "indel"),
  passtype = c("vafbased", "rescued", "any"),
  combine.mnv = FALSE
)

rescued(x, muttype = c("both", "snv", "indel"))

# S4 method for class 'SCAN2'
rescued(x, muttype = c("both", "snv", "indel"))

# S4 method for class 'summary.SCAN2'
rescued(x, muttype = c("both", "snv", "indel"))

# S4 method for class 'list'
rescued(x, muttype = c("both", "snv", "indel"))

all_calls(x, muttype = c("both", "snv", "indel"))

# S4 method for class 'SCAN2'
all_calls(x, muttype = c("both", "snv", "indel"))

# S4 method for class 'summary.SCAN2'
all_calls(x, muttype = c("both", "snv", "indel"))

# S4 method for class 'list'
all_calls(x, muttype = c("both", "snv", "indel"))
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

- passtype:

  `"vafbased"`, `"rescued"` or `"any"`; see Details.

- combine.mnv:

  If `TRUE`, merge adjacent SNV calls into MNVs.

## Value

A data.table with one row per call: a `sample` column followed by all
columns of
[`dat()`](https://jluquette.github.io/r-scan2/reference/dat.md). If
there are no calls, a table with 0 rows and the same columns.

## Details

`passtype="vafbased"` returns sites with `pass == TRUE`, the first-pass
calls made by
[`call_mutations()`](https://jluquette.github.io/r-scan2/reference/call_mutations.md).
`passtype="rescued"` returns sites with `rescue == TRUE`, the extra
calls made by
[`mutsig_rescue()`](https://jluquette.github.io/r-scan2/reference/mutsig_rescue.md).
`passtype="any"` returns both. `rescued()` and `all_calls()` are
shortcuts for `passtype="rescued"` and `passtype="any"`.

For a
[summary.SCAN2](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)
object the calls come from a small uncompressed table, so this is fast.
For a list of objects, the calls of all objects are stacked into one
table.

With `combine.mnv=TRUE`, SNV calls at adjacent positions are merged into
one multi-nucleotide variant row by
[`helper_combine_mnv()`](https://jluquette.github.io/r-scan2/reference/mnv.md)
(see [`mnv()`](https://jluquette.github.io/r-scan2/reference/mnv.md)).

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
[`rescue_candidates()`](https://jluquette.github.io/r-scan2/reference/rescue_candidates.md),
[`shared()`](https://jluquette.github.io/r-scan2/reference/shared.md),
[`target_fdr()`](https://jluquette.github.io/r-scan2/reference/target_fdr.md),
[`training()`](https://jluquette.github.io/r-scan2/reference/training.md),
[`version()`](https://jluquette.github.io/r-scan2/reference/version.md)

## Examples

``` r
s <- example_scan2(summary=TRUE)
# The small example region has no calls, so these tables have 0 rows
passing(s)
#> Empty data.table (0 rows and 83 cols): sample,chr,pos,dbsnp,refnt,altnt...
passing(s, muttype="snv", combine.mnv=TRUE)
#> Empty data.table (0 rows and 83 cols): sample,chr,pos,dbsnp,refnt,altnt...
rescued(s)
#> Empty data.table (0 rows and 83 cols): sample,chr,pos,dbsnp,refnt,altnt...
all_calls(list(s, s))
#> Empty data.table (0 rows and 82 cols): sample,chr,pos,dbsnp,refnt,altnt...
```
