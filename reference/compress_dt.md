# Compress tables stored in summary objects

`compress_dt()` serializes and compresses a table (or any R object) into
a raw vector; `decompress_dt()` restores it. Summary objects store their
large tables this way, so use `decompress_dt()` to read them, e.g.
`decompress_dt(s@gatk)`.

## Usage

``` r
compress_dt(x)

decompress_dt(x)
```

## Arguments

- x:

  For `compress_dt()`, the object to compress. For `decompress_dt()`, a
  raw vector made by `compress_dt()`, or a data.table.

## Value

`compress_dt()`: a raw vector. `decompress_dt()`: the original object.

## Details

Compression uses
[`qs2::qs_serialize()`](https://rdrr.io/pkg/qs2/man/qs_serialize.html).
Summaries made by scan2 before 2.0 were compressed with the `qs`
package, which was archived on CRAN. `decompress_dt()` recognizes these
by their header and reads them with `qs` if it is installed; otherwise
it stops and suggests installing `qs` or re-creating the summary from
the full SCAN2 object.

Both functions return their input unchanged if it is already in the
target form (a raw vector for `compress_dt()`, a data.table for
`decompress_dt()`), so they are safe to call twice.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other summary objects:
[`approxify()`](https://jluquette.github.io/r-scan2/reference/approxify.md),
[`compress_spatial_sens()`](https://jluquette.github.io/r-scan2/reference/compress_spatial_sens.md),
[`filter_gatk_potentially_shared()`](https://jluquette.github.io/r-scan2/reference/summarize_gatk.md),
[`load_summary()`](https://jluquette.github.io/r-scan2/reference/load_summary.md),
[`quantize_raw1()`](https://jluquette.github.io/r-scan2/reference/quantize_raw1.md),
[`summarize_call_mutations_and_mutburden()`](https://jluquette.github.io/r-scan2/reference/summarize_call_mutations_and_mutburden.md),
[`summary,SCAN2-method`](https://jluquette.github.io/r-scan2/reference/make_summary_scan2.md),
[`summary.SCAN2-class`](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)

## Examples

``` r
dt <- data.table::data.table(chr="22", pos=c(30001447L, 30002130L), af=c(0.5, 0.33))
r <- compress_dt(dt)
class(r)
#> [1] "raw"
all.equal(decompress_dt(r), dt)
#> [1] TRUE

s <- example_scan2(summary=TRUE)
decompress_dt(s@gatk)[1:3, .(chr, pos, refnt, altnt, muttype)]
#>       chr      pos  refnt  altnt muttype
#>    <char>    <int> <char> <char>  <char>
#> 1:     22 30008461      G      A     snv
#> 2:     22 30015375      T  TTTTG   indel
#> 3:     22 30015574      T     TG   indel
```
