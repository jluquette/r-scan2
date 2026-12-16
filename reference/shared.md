# Mutations shared between cells

Finds somatic mutations present in more than one cell of a list. Shared
mutations are different from clonal mutations, which SCAN2 defines as
present in the bulk.

## Usage

``` r
shared(
  x,
  muttype = c("both", "snv", "indel"),
  method = c("calls", "classifier")
)

# S4 method for class 'list'
shared(
  x,
  muttype = c("both", "snv", "indel"),
  method = c("calls", "classifier")
)
```

## Arguments

- x:

  A non-empty list whose elements are all
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  or all
  [summary.SCAN2](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)
  objects. There is only a list method.

- muttype:

  Which mutation type to consider: `"both"`, `"snv"` or `"indel"`.

- method:

  `"calls"` or `"classifier"`; see Details.

## Value

A data.table that always has the columns `chr`, `pos`, `refnt`, `altnt`,
`muttype`, `mutsig`, the single cell `af` and `dp`, `n.way` (the number
of cells sharing the mutation) and `samples` (the sharing cells' names
joined by `&`). With `method="calls"` there is one row per cell carrying
the mutation, with a `sample` column. With `method="classifier"` there
is one row per shared pair, with columns from both cells suffixed `.x`
and `.y`, and `n.way` is always 2.

## Details

Two methods are available:

- `"calls"`: mutations that are VAF-based calls
  ([`passing()`](https://jluquette.github.io/r-scan2/reference/passing.md))
  in two or more cells. Finds sharing among any number of cells.

- `"classifier"`: for every pair of cells,
  [`shared_classifier()`](https://jluquette.github.io/r-scan2/reference/shared_classifier.md)
  marks a site as shared when it is a call in at least one of the two
  cells and has enough alt reads in both, a simple scheme based on Ganz
  et al. (2024). It is more sensitive than `"calls"` because only one
  cell needs to call the mutation, but it only finds 2-way sharing.

The classifier decompresses
[`dat()`](https://jluquette.github.io/r-scan2/reference/dat.md) with
`type="shared"` for every object at once: about 20 MB per summary object
and about 500 MB per full `SCAN2` object, plus about 1 GB while
comparing a pair. Prefer summary objects, and use fewer than about 25
full objects.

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
[`target_fdr()`](https://jluquette.github.io/r-scan2/reference/target_fdr.md),
[`training()`](https://jluquette.github.io/r-scan2/reference/training.md),
[`version()`](https://jluquette.github.io/r-scan2/reference/version.md)

## Examples

``` r
s <- example_scan2(summary=TRUE)
# With only one example cell (used twice), no mutations are shared
shared(list(s, s))
#> Empty data.table (0 rows and 11 cols): chr,pos,refnt,altnt,sample,muttype...
```
