# Restrict matrix operations to one thread

Sets the BLAS and OpenMP thread counts to 1 until the calling function
exits. SCAN2 parallelizes over genome chunks, so multithreaded matrix
operations inside a chunk only compete for cores; one thread also keeps
floating point results independent of the number of cores.

## Usage

``` r
single_thread_blas(envir = parent.frame(), quiet = FALSE)
```

## Arguments

- envir:

  Environment of the function whose exit restores the OpenMP thread
  count; by default the caller.

- quiet:

  If `FALSE`, print a message.

## Value

Invisibly, the OpenMP thread count before the call.

## Details

`RhpcBLASctl::blas_set_num_threads(1)` alone does not work for OpenMP
builds of OpenBLAS (e.g. conda-forge's `openblas=*=openmp*`), so the
OpenMP thread count is also set to 1. The OpenMP setting is restored
when the calling function exits (via
[`on.exit()`](https://rdrr.io/r/base/on.exit.html) in `envir`), so other
OpenMP users such as data.table are not left single-threaded. The
setting applies to the current process only: future workers do not
inherit it, so call it at the start of every worker function too.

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
[`perfcheck()`](https://jluquette.github.io/r-scan2/reference/perfcheck.md),
[`run_chunked_pipeline()`](https://jluquette.github.io/r-scan2/reference/run_pipeline.md)

## Examples

``` r
f <- function() {
    single_thread_blas(quiet=TRUE)
    RhpcBLASctl::omp_get_max_threads()   # 1 inside f()
}
f()
#> [1] 1
RhpcBLASctl::omp_get_max_threads()       # restored
#> [1] 4
```
