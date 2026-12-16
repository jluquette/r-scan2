# Empirical CIGAR scores of sites against a null set

Scores how unusual each test site's rate of indel (`which="id"`) or
clipping (`which="hs"`) CIGAR operations is, compared with a null set of
germline het sites. The score is the fraction of null sites whose bulk
rate and single cell rate are both at least the test site's. A site with
many more such operations in the single cell than in the bulk gets a
score near 0.
[`compute_excess_cigar_scores()`](https://jluquette.github.io/r-scan2/reference/compute_excess_cigar_scores.md)
uses these scores for the CIGAR filters.

## Usage

``` r
cigar_emp_score(
  training,
  test,
  which = c("id", "hs"),
  legacy = FALSE,
  quiet = FALSE
)
```

## Arguments

- training:

  The null set: a data.frame with columns `<which>.score.x` and
  `<which>.score.y`.

- test:

  The sites to score: a data.frame with the same columns plus
  `dp.cigars` and `dp.cigars.bulk`.

- which:

  `"id"` for insertions and deletions, `"hs"` for hard and soft clips.

- legacy:

  If `TRUE`, do not special-case sites with no CIGAR reads, matching the
  original SCAN2.

- quiet:

  Unused; kept for compatibility.

## Value

A numeric vector of scores in `[0, 1]`, one per row of `test` (`NA` or
`NaN` where the site's counts are missing); `numeric(0)` if `test` has
no rows.

## Details

The rates are the `*.score.x` (bulk) and `*.score.y` (single cell)
columns made by
[`compute_cigar_scores()`](https://jluquette.github.io/r-scan2/reference/compute_cigar_scores.md).
Each score is a count of null sites divided by a count of null sites, so
the counts are made for all test sites at once by sorting, in compiled
code: the time grows as `(n + m) log m` for `n` test and `m` null sites,
not `n * m`. Results are exactly those of comparing every test site with
every null site as R would (`mean(xt >= x & yt >= y, na.rm=TRUE)`). `NA`
rates among the null sites are ignored. Outside legacy mode, a site with
no reads in the single cell or bulk CIGAR counts gets 0, which usually
fails the filter. In legacy mode, as in the original SCAN2, such a site
has `NaN` rates and gets `NaN`.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other cigar filters:
[`cigar_get_null_sites()`](https://jluquette.github.io/r-scan2/reference/cigar_get_null_sites.md),
[`compute_cigar_scores()`](https://jluquette.github.io/r-scan2/reference/compute_cigar_scores.md),
[`read_cigar_data()`](https://jluquette.github.io/r-scan2/reference/read_cigar_data.md)

## Examples

``` r
set.seed(1)
null <- data.frame(id.score.x=runif(200, 0, 0.05), id.score.y=runif(200, 0, 0.05))
test <- data.frame(id.score.x=c(0.01, 0), id.score.y=c(0.01, 0.2),
    dp.cigars=30, dp.cigars.bulk=40)
cigar_emp_score(null, test, which="id", quiet=TRUE)   # the 2nd site is unusual
#> [1] 0.66 0.00
```
