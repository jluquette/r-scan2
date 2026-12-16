# Lossy compression of numeric vectors into bytes

`quantize_raw1()` stores each value of a numeric vector in one byte and
`quantize_raw2()` in two, instead of 8, by rounding values onto an
evenly spaced grid between `a` and `b`. `unquantize_raw1()` and
`unquantize_raw2()` turn them back into approximate values. Summary
objects use them to store large tables of sensitivities and allele
fractions.

## Usage

``` r
quantize_raw1(x, a = min(x, na.rm = TRUE), b = max(x, na.rm = TRUE))

unquantize_raw1(x, a = attr(x, "a"), b = attr(x, "b"))

quantize_raw2(x, a = min(x, na.rm = TRUE), b = max(x, na.rm = TRUE))

unquantize_raw2(x, a = attr(x, "a"), b = attr(x, "b"))
```

## Arguments

- x:

  For `quantize_raw1()` and `quantize_raw2()`, a numeric vector. For the
  `unquantize` functions, the raw vector they returned.

- a, b:

  Range of the grid. By default the range of `x` when quantizing, and
  the attributes `a` and `b` stored by the quantizing function when
  unquantizing.

## Value

`quantize_raw1()`: a raw vector as long as `x`. `quantize_raw2()`: a raw
vector twice as long as `x`. Both have attributes `a` and `b`. The
`unquantize` functions: a numeric vector of the approximate values.

## Details

`quantize_raw1()` maps `x` onto the 255 values `0, ..., 254`, so values
are recovered to within `(b - a)/254`; `quantize_raw2()` uses
`0, ..., 65534`, within `(b - a)/65534`. Values are rounded down
(truncated), so recovered values are never larger than the originals.
`NA` is stored as the largest code (255 or 65535) and restored as `NA`.

The grid is even, so values spread over several orders of magnitude lose
most precision at the small end: take logs first. Values outside
`[a, b]` are not supported.

`quantize_raw2()` stores each value as two bytes, low byte first, so its
result is twice as long as `x`: it cannot be a column of the same
data.table as `x`. `unquantize_raw2()` is slow, but much faster than
loading a full SCAN2 object.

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
[`summarize_call_mutations_and_mutburden()`](https://jluquette.github.io/r-scan2/reference/summarize_call_mutations_and_mutburden.md),
[`summary,SCAN2-method`](https://jluquette.github.io/r-scan2/reference/make_summary_scan2.md),
[`summary.SCAN2-class`](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)

## Examples

``` r
x <- c(0.1, 0.25, NA, 0.9)
q1 <- quantize_raw1(x)
q1
#> [1] 00 2f ff fe
#> attr(,"a")
#> [1] 0.1
#> attr(,"b")
#> [1] 0.9
unquantize_raw1(q1)
#> [1] 0.1000000 0.2480315        NA 0.9000000
q2 <- quantize_raw2(x)
length(q2)
#> [1] 8
unquantize_raw2(q2)
#> [1] 0.1000000 0.2499924        NA 0.9000000
```
