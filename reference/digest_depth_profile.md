# Joint depth distribution of a single cell and the bulk

Tabulates how many genome positions have each combination of single cell
and bulk sequencing depth. SCAN2 uses this depth profile to estimate the
fraction of the genome where calling is possible. Used by the SCAN2
pipeline step `digest_depth.R`;
[`add_depth_profile()`](https://jluquette.github.io/r-scan2/reference/add_depth_profile.md)
reads the saved result.

## Usage

``` r
digest_depth_profile(
  object,
  matrix.path,
  clamp.dp = 500,
  grs.for.parallelization = analysis_set_tiling_for_parallelization(object),
  quiet = TRUE,
  report.mem = TRUE
)
```

## Arguments

- object:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object for one single cell.

- matrix.path:

  Path to the tabix-indexed joint depth matrix of all samples.

- clamp.dp:

  Depths above this are counted as `clamp.dp`.

- grs.for.parallelization:

  [GenomicRanges::GRanges](https://rdrr.io/pkg/GenomicRanges/man/GRanges-class.html)
  of tiles: the positions counted.

- quiet:

  Unused; kept for compatibility.

- report.mem:

  Passed to
  [`perfcheck()`](https://jluquette.github.io/r-scan2/reference/perfcheck.md).

## Value

A list: `dptab`, a `(clamp.dp+1) x (clamp.dp+1)` table of autosomal
position counts by single cell depth (rows) and bulk depth (columns),
all zero if no autosomes are analyzed; `dptabs.sex`, a list of such
tables named by sex chromosome (empty if none are analyzed); and
`clamp.dp`.

## Details

The per-position depths of both samples are read from the joint depth
matrix of all samples in one streaming pass over the tiles, in compiled
code that holds no part of the matrix in memory, with depths above
`clamp.dp` set to `clamp.dp`; the tables are those that summing
[`digest_depth_2sample()`](https://jluquette.github.io/r-scan2/reference/read_depth_2sample.md)
over the tiles gives. Decompression uses `scan2.threads` threads (else
as many as the
[`future::plan()`](https://future.futureverse.org/reference/plan.html)
has workers). Autosomes are summed into one table; each sex chromosome
gets its own table, so that, e.g., the near-zero chrY depth of a female
does not distort the autosomal profile.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other pipeline entry points:
[`combine_permutations()`](https://jluquette.github.io/r-scan2/reference/combine_permutations.md),
[`join_phased_hsnps()`](https://jluquette.github.io/r-scan2/reference/join_phased_hsnps.md),
[`make_callable_regions()`](https://jluquette.github.io/r-scan2/reference/make_callable_regions.md),
[`make_integrated_table()`](https://jluquette.github.io/r-scan2/reference/make_integrated_table.md),
[`make_permuted_mutations()`](https://jluquette.github.io/r-scan2/reference/make_permuted_mutations.md),
[`mutsig_rescue()`](https://jluquette.github.io/r-scan2/reference/mutsig_rescue.md),
[`perfcheck()`](https://jluquette.github.io/r-scan2/reference/perfcheck.md),
[`run_chunked_pipeline()`](https://jluquette.github.io/r-scan2/reference/run_pipeline.md),
[`single_thread_blas()`](https://jluquette.github.io/r-scan2/reference/single_thread_blas.md)

## Examples

``` r
if (FALSE) { # \dontrun{
# Needs the joint depth matrix made by the pipeline
x <- make_scan(single.cell="h25", config.path="config.yaml")
dp <- digest_depth_profile(x, matrix.path="joint_depth_matrix.tab.gz")
with(dp, save(dptab, dptabs.sex, clamp.dp, file="depth_profile.rda"))
} # }
```
