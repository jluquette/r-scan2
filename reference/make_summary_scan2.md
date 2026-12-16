# Summarize a SCAN2 object

Makes the compact
[summary.SCAN2](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)
object of a
[SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
analysis, for saving, sharing, plotting and comparing cells.
`summary(x)` is the same as `make_summary_scan2(x)`.

## Usage

``` r
# S4 method for class 'SCAN2'
summary(object, ...)

make_summary_scan2(object, preserve.object = TRUE, quiet = FALSE)
```

## Arguments

- object:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object, normally after the full pipeline.

- ...:

  Ignored. [`summary()`](https://rdrr.io/r/base/summary.html) always
  uses the defaults of `make_summary_scan2()`.

- preserve.object:

  If `TRUE`, leave `object` unchanged; see Details.

- quiet:

  If `TRUE`, print no progress messages.

## Value

A
[summary.SCAN2](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)
object.

## Details

Each part of the object is summarized by its own function (see
[`summarize_gatk()`](https://jluquette.github.io/r-scan2/reference/summarize_gatk.md)).
The slowest part is
[`summarize_call_mutations_and_mutburden()`](https://jluquette.github.io/r-scan2/reference/summarize_call_mutations_and_mutburden.md),
which recalls mutations and re-estimates burden over a grid of calling
parameters: about 40 minutes for a ~30X human cell.

That function changes calling parameters, so by default it works on a
copy of the object, which doubles memory use (more with parallel
workers). With `preserve.object=FALSE` it works on `object` itself,
which saves the memory but leaves `object` invalid afterwards: use it
only on an object that is also saved on disk.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other summary objects:
[`approxify()`](https://jluquette.github.io/r-scan2/reference/approxify.md),
[`compress_dt()`](https://jluquette.github.io/r-scan2/reference/compress_dt.md),
[`compress_spatial_sens()`](https://jluquette.github.io/r-scan2/reference/compress_spatial_sens.md),
[`filter_gatk_potentially_shared()`](https://jluquette.github.io/r-scan2/reference/summarize_gatk.md),
[`load_summary()`](https://jluquette.github.io/r-scan2/reference/load_summary.md),
[`quantize_raw1()`](https://jluquette.github.io/r-scan2/reference/quantize_raw1.md),
[`summarize_call_mutations_and_mutburden()`](https://jluquette.github.io/r-scan2/reference/summarize_call_mutations_and_mutburden.md),
[`summary.SCAN2-class`](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)

## Examples

``` r
# The example summary, made by summary(example_scan2())
s <- example_scan2(summary=TRUE)
class(s)
#> [1] "summary.SCAN2"
#> attr(,"package")
#> [1] "scan2"
s@call.mutations.and.mutburden$selected.target.fdr
#> [1] 0.01

if (FALSE) { # \dontrun{
# Takes about 30 s on the tiny example object, 40 min on a human cell
s <- summary(example_scan2())
s <- make_summary_scan2(example_scan2(), quiet=TRUE)
} # }
```
