# Compress the spatial sensitivity tables of summary objects

The 1 kb spatial sensitivity profile and the table of germline training
sites are the largest tables in a summary object. These functions shrink
them more than 10-fold for storage in the `@spatial.sensitivity` slot of
a
[summary.SCAN2](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)
object, and restore them.

## Usage

``` r
compress_spatial_sens(tab, q = quantize_raw2)

decompress_spatial_sens(comptab, unq = unquantize_raw2)

compress_spatial_training(tab)

decompress_spatial_training(comptab)
```

## Arguments

- tab:

  For `compress_spatial_sens()`, a tile table with columns `chr`,
  `start`, `end` and the six columns above (from
  `@spatial.sensitivity$data` of a
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object). For `compress_spatial_training()`, a site table with columns
  `chr`, `pos`, `refnt`, `altnt`, `muttype`, `af`, `dp` and
  `training.pass`.

- q:

  Quantizing function,
  [`quantize_raw1()`](https://jluquette.github.io/r-scan2/reference/quantize_raw1.md)
  or
  [`quantize_raw2()`](https://jluquette.github.io/r-scan2/reference/quantize_raw1.md).

- comptab:

  A list made by the matching compressing function.

- unq:

  Unquantizing function matching `q`.

## Value

The compressing functions: a list with `chrom.rle` (an
[`rle()`](https://rdrr.io/r/base/rle.html)) and compressed tables `dt1`
(and `dt2` for the sensitivity table). The decompressing functions: a
[data.table::data.table](https://rdrr.io/pkg/data.table/man/data.table.html)
with the original columns, numeric values approximate.

## Details

`compress_spatial_sens()` run-length encodes the chromosome column,
compresses `start` and `end` with
[`compress_dt()`](https://jluquette.github.io/r-scan2/reference/compress_dt.md)
and quantizes the allele balance (`gp.mu`, `gp.sd`) and predicted
sensitivity (`pred.snv.maj`, `pred.snv.min`, `pred.indel.maj`,
`pred.indel.min`) columns with `q`, each column with its own range,
before compressing them. `compress_spatial_training()` does the same for
a table of training sites, quantizing only `af`, to one byte.
Quantization is lossy: see
[`quantize_raw1()`](https://jluquette.github.io/r-scan2/reference/quantize_raw1.md).

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other summary objects:
[`approxify()`](https://jluquette.github.io/r-scan2/reference/approxify.md),
[`compress_dt()`](https://jluquette.github.io/r-scan2/reference/compress_dt.md),
[`filter_gatk_potentially_shared()`](https://jluquette.github.io/r-scan2/reference/summarize_gatk.md),
[`load_summary()`](https://jluquette.github.io/r-scan2/reference/load_summary.md),
[`quantize_raw1()`](https://jluquette.github.io/r-scan2/reference/quantize_raw1.md),
[`summarize_call_mutations_and_mutburden()`](https://jluquette.github.io/r-scan2/reference/summarize_call_mutations_and_mutburden.md),
[`summary,SCAN2-method`](https://jluquette.github.io/r-scan2/reference/make_summary_scan2.md),
[`summary.SCAN2-class`](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)

## Examples

``` r
s <- example_scan2(summary=TRUE)
sens <- decompress_spatial_sens(s@spatial.sensitivity$predicted.sensitivity)
sens[!is.na(pred.snv.maj)][1:3]
#>      chr    start      end         gp.mu    gp.sd pred.snv.maj pred.snv.min
#>    <int>    <int>    <int>         <num>    <num>        <num>        <num>
#> 1:    22 16050001 16051000 -7.520511e-05 1.792685            0 5.425751e-12
#> 2:    22 16051001 16052000 -7.520511e-05 1.792685            0 1.882736e-11
#> 3:    22 16052001 16053000 -7.520511e-05 1.792685            0 1.736466e-11
#>    pred.indel.maj pred.indel.min
#>             <num>          <num>
#> 1:   1.686057e-11   1.116907e-11
#> 2:   1.131813e-11   9.069766e-12
#> 3:   1.091404e-11   9.132387e-12
training <- decompress_spatial_training(s@spatial.sensitivity$spatial.training)
training[1:3]
#>       chr      pos  refnt  altnt muttype        af    dp training.pass
#>    <char>    <int> <char> <char>  <char>     <num> <int>        <lgcl>
#> 1:     22 30001447      G      A     snv 0.5000000    24         FALSE
#> 2:     22 30002130      G      A     snv 0.5000000    20         FALSE
#> 3:     22 30002440      T      G     snv 0.3307087    27         FALSE

# Compress the full-resolution table of a SCAN2 object
x <- example_scan2()
tab <- x@spatial.sensitivity$data[, .(chr, start, end, gp.mu, gp.sd,
    pred.snv.maj, pred.snv.min, pred.indel.maj, pred.indel.min)]
comp <- compress_spatial_sens(tab)
c(original=object.size(tab), compressed=object.size(comp))
#>   original compressed 
#>    3081168     219384 
```
