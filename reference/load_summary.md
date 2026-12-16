# Load saved summary objects

Loads
[summary.SCAN2](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)
objects saved with [`save()`](https://rdrr.io/r/base/save.html) in
`.rda` files, one per file.

## Usage

``` r
load_summary(paths, quiet = FALSE)
```

## Arguments

- paths:

  Paths to `.rda` files. If missing, all files in the working directory
  whose names end in `.rda`.

- quiet:

  If `TRUE`, do not print each path as it is loaded.

## Value

For one path, the summary object, or `NULL` if the file was skipped.
Otherwise a list of summary objects named by single cell (the
`@single.cell` slot), without the skipped files.

## Details

Each file must contain exactly one object. Files whose object is not a
`summary.SCAN2` are skipped with a warning. With `paths` missing, every
`.rda` file in the working directory is loaded: this is slow if some of
them hold large objects such as full SCAN2 objects.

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
[`quantize_raw1()`](https://jluquette.github.io/r-scan2/reference/quantize_raw1.md),
[`summarize_call_mutations_and_mutburden()`](https://jluquette.github.io/r-scan2/reference/summarize_call_mutations_and_mutburden.md),
[`summary,SCAN2-method`](https://jluquette.github.io/r-scan2/reference/make_summary_scan2.md),
[`summary.SCAN2-class`](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)

## Examples

``` r
s <- example_scan2(summary=TRUE)
f <- tempfile(fileext=".rda")
save(s, file=f)
s2 <- load_summary(f, quiet=TRUE)
s2@single.cell
#> [1] "h25"
names(load_summary(c(f, f), quiet=TRUE))
#> [1] "h25" "h25"
```
