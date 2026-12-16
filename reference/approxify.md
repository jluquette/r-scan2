# Store a distribution as a frequency table

`approxify()` rounds values and counts each rounded value, so the
distribution of a large vector can be stored in little memory: the
allele fractions of ~2 million germline SNPs shrink from ~18 MB to ~68
kB with 3 digits. `unapproxify()` expands the table back into a vector
of rounded values, for
[`quantile()`](https://rdrr.io/r/stats/quantile.html),
[`ecdf()`](https://rdrr.io/r/stats/ecdf.html) and the like.
`approxify_to_density()` smooths the table into a density curve. Summary
objects store distributions this way.

## Usage

``` r
approxify(x, n.digits = 3)

unapproxify(a)

approxify_to_density(atab, from, to, map.fn = identity, ...)
```

## Arguments

- x:

  A numeric vector.

- n.digits:

  Number of decimal places to round to.

- a, atab:

  A table made by `approxify()`.

- from, to:

  Currently ignored: the density is always computed on \[0, 1\].

- map.fn:

  Function applied to the rounded values before smoothing, e.g. to
  transform them.

- ...:

  Further arguments to
  [`stats::density()`](https://rdrr.io/r/stats/density.html), e.g. `bw`.

## Value

`approxify()`: a [`base::table()`](https://rdrr.io/r/base/table.html) of
counts named by rounded value (`NA`s are dropped). `unapproxify()`: a
numeric vector of the rounded values, sorted. `approxify_to_density()`:
a list with the density's `x` and `y`.

## Details

With well-chosen `n.digits`, statistics of the unapproxified vector are
nearly identical to those of the original. `approxify_to_density()`
calls [`stats::density()`](https://rdrr.io/r/stats/density.html) with
the counts as weights on the interval \[0, 1\], so it suits values such
as allele fractions and p-values.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other summary objects:
[`compress_dt()`](https://jluquette.github.io/r-scan2/reference/compress_dt.md),
[`compress_spatial_sens()`](https://jluquette.github.io/r-scan2/reference/compress_spatial_sens.md),
[`filter_gatk_potentially_shared()`](https://jluquette.github.io/r-scan2/reference/summarize_gatk.md),
[`load_summary()`](https://jluquette.github.io/r-scan2/reference/load_summary.md),
[`quantize_raw1()`](https://jluquette.github.io/r-scan2/reference/quantize_raw1.md),
[`summarize_call_mutations_and_mutburden()`](https://jluquette.github.io/r-scan2/reference/summarize_call_mutations_and_mutburden.md),
[`summary,SCAN2-method`](https://jluquette.github.io/r-scan2/reference/make_summary_scan2.md),
[`summary.SCAN2-class`](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)

## Examples

``` r
set.seed(1)
af <- rbeta(1e4, 10, 10)
a <- approxify(af, n.digits=2)
length(a)
#> [1] 69
quantile(af, c(0.1, 0.5, 0.9))
#>       10%       50%       90% 
#> 0.3587828 0.4985719 0.6458061 
quantile(unapproxify(a), c(0.1, 0.5, 0.9))
#>  10%  50%  90% 
#> 0.36 0.50 0.65 
d <- suppressWarnings(approxify_to_density(a))
plot(d, type="l", xlab="Allele fraction", ylab="Density")


s <- example_scan2(summary=TRUE)
summary(unapproxify(s@ab.distn$training.sites$af))
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.0000  0.2087  0.4700  0.4756  0.7037  1.0000 
```
