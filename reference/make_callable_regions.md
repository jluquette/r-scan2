# Callable regions of a single cell

Finds the regions where both the single cell and the bulk have enough
depth for calling, from the joint depth matrix. Used by the SCAN2
pipeline step `make_callable_regions_bed.R`, which writes them as a BED
file for permutations.

## Usage

``` r
make_callable_regions(
  object,
  matrix.path,
  muttype = c("snv", "indel"),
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

- muttype:

  `"snv"` or `"indel"`.

- grs.for.parallelization:

  [GenomicRanges::GRanges](https://rdrr.io/pkg/GenomicRanges/man/GRanges-class.html)
  of non-overlapping tiles, in order: the positions considered, and
  where runs are split.

- quiet:

  Unused; kept for compatibility.

- report.mem:

  Passed to
  [`perfcheck()`](https://jluquette.github.io/r-scan2/reference/perfcheck.md).

## Value

A list: `regions` (a
[GenomicRanges::GRanges](https://rdrr.io/pkg/GenomicRanges/man/GRanges-class.html)
of callable regions), `sc.sample`, `bulk.sample`, `min.sc.dp` and
`min.bulk.dp`.

## Details

Positions with single cell depth of at least `min.sc.dp` and bulk depth
of at least `min.bulk.dp` are merged into ranges, tile by tile, as
[`compute_callable_region()`](https://jluquette.github.io/r-scan2/reference/read_depth_2sample.md)
does for one tile: a run of callable positions that crosses a tile
boundary gives one range on each side. Both minimums are the object's
static filter parameters for `muttype` (config keys `snv_min_sc_dp`,
`snv_min_bulk_dp` and the `indel_` equivalents). The matrix is streamed
in compiled code, holding none of it in memory, with the tiles shared
among `scan2.threads` threads (else as many as the
[`future::plan()`](https://future.futureverse.org/reference/plan.html)
has workers); the result does not depend on the number.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other pipeline entry points:
[`combine_permutations()`](https://jluquette.github.io/r-scan2/reference/combine_permutations.md),
[`digest_depth_profile()`](https://jluquette.github.io/r-scan2/reference/digest_depth_profile.md),
[`join_phased_hsnps()`](https://jluquette.github.io/r-scan2/reference/join_phased_hsnps.md),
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
cr <- make_callable_regions(x, matrix.path="joint_depth_matrix.tab.gz", muttype="snv")
} # }
```
