# Classify mutations as shared or private between two cells

Joins the candidate tables of two single cells and labels each site that
passes in at least one cell as shared, private or indeterminate. Use it
to find mutations present in both cells, e.g. to infer lineage, with
more sensitivity than requiring a passing call in both.

## Usage

``` r
shared_classifier(d1, d2, min.shared.alt = 3)
```

## Arguments

- d1, d2:

  [data.table::data.table](https://rdrr.io/pkg/data.table/man/data.table.html)s
  of sites for two cells, with columns `chr`, `pos`, `refnt`, `altnt`,
  `pass`, `scalt` and `dp`. Both must have an index (not a key) on
  `chr`, `pos`, `refnt`, `altnt`: call
  `data.table::setindex(d, chr, pos, refnt, altnt)` first.

- min.shared.alt:

  Minimum number of alt reads in each cell for a site to be called
  shared.

## Value

The merged
[data.table::data.table](https://rdrr.io/pkg/data.table/man/data.table.html),
with a `classification` column: `"shared"`, `"private"`,
`"indeterminate"` or `"none"`. An error if either table lacks the index.

## Details

The tables are full-joined on `chr`, `pos`, `refnt` and `altnt`; columns
from `d1` get the suffix `.x` and from `d2` the suffix `.y`. A site that
passes in at least one cell is then classified, in this order:

- `"shared"`: both cells have at least `min.shared.alt` alt reads.

- `"private"`: either cell has 0 alt reads (or the site is missing from
  it), and both cells have depth above 5 (or missing depth).

- `"indeterminate"`: neither of the above.

All other sites are `"none"`. This is a crude method and only handles
two cells;
[`shared()`](https://jluquette.github.io/r-scan2/reference/shared.md)
with `method="classifier"` applies it to every pair of cells in a list.
Only the `pass` column counts as passing (signature rescue calls are not
considered). The default `min.shared.alt=3` was raised from the 2 (`>1`)
used in Ganz et al. 2024.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## Examples

``` r
d1 <- data.table::data.table(chr="22", pos=c(100L, 200L, 300L, 400L),
    refnt="C", altnt="T", pass=c(TRUE, TRUE, TRUE, FALSE),
    scalt=c(5L, 4L, 6L, 3L), dp=c(20L, 15L, 25L, 10L))
d2 <- data.table::data.table(chr="22", pos=c(100L, 200L, 300L, 400L),
    refnt="C", altnt="T", pass=c(FALSE, FALSE, NA, FALSE),
    scalt=c(4L, 0L, 1L, 3L), dp=c(18L, 12L, 3L, 12L))
data.table::setindex(d1, chr, pos, refnt, altnt)
data.table::setindex(d2, chr, pos, refnt, altnt)
shared_classifier(d1, d2)[, .(pos, scalt.x, scalt.y, classification)]
#>      pos scalt.x scalt.y classification
#>    <int>   <int>   <int>         <char>
#> 1:   100       5       4         shared
#> 2:   200       4       0        private
#> 3:   300       6       1  indeterminate
#> 4:   400       3       3           none
```
