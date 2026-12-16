# Time an expression and report memory use

Evaluates `expr` and returns a one-line report of its CPU and elapsed
time and, optionally, R's memory use. The pipeline functions use it to
log each step of each chunk.

## Usage

``` r
perfcheck(msg, expr, print.header = FALSE, report.mem = TRUE)
```

## Arguments

- msg:

  Label for the step.

- expr:

  Expression to evaluate, in the caller's environment, so assignments
  inside it are visible afterwards.

- print.header:

  If `TRUE`, return only the column header line; `msg` and `expr` are
  ignored and nothing is evaluated.

- report.mem:

  If `TRUE`, report memory use in Mb; otherwise `NA`.

## Value

A character string: step label, memory used (Mb), peak memory (Mb), CPU
time (s) and elapsed time (s). With `print.header=TRUE`, the header
line.

## Details

CPU time is user plus system time, including child processes. With
`report.mem=TRUE`, [`gc()`](https://rdrr.io/r/base/gc.html) is run
before timing and afterwards (`full=TRUE, reset=TRUE`) to read the
memory in use and the peak since the last reset. Each
[`gc()`](https://rdrr.io/r/base/gc.html) takes 1-2 s: unnoticeable on
whole genomes but most of the runtime on small test data.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other pipeline entry points:
[`combine_permutations()`](https://jluquette.github.io/r-scan2/reference/combine_permutations.md),
[`digest_depth_profile()`](https://jluquette.github.io/r-scan2/reference/digest_depth_profile.md),
[`join_phased_hsnps()`](https://jluquette.github.io/r-scan2/reference/join_phased_hsnps.md),
[`make_callable_regions()`](https://jluquette.github.io/r-scan2/reference/make_callable_regions.md),
[`make_integrated_table()`](https://jluquette.github.io/r-scan2/reference/make_integrated_table.md),
[`make_permuted_mutations()`](https://jluquette.github.io/r-scan2/reference/make_permuted_mutations.md),
[`mutsig_rescue()`](https://jluquette.github.io/r-scan2/reference/mutsig_rescue.md),
[`run_chunked_pipeline()`](https://jluquette.github.io/r-scan2/reference/run_pipeline.md),
[`single_thread_blas()`](https://jluquette.github.io/r-scan2/reference/single_thread_blas.md)

## Examples

``` r
perfcheck(print.header=TRUE)
#> [1] "                                 Step (chunk) |  Mem Mb    Peak Mb Time(s) Elapsed"
perfcheck("sum", s <- sum(as.numeric(1:1e6)), report.mem=FALSE)
#> [1] "                                     sum |     NA       NA   0.0   0.0"
s
#> [1] 500000500000
```
