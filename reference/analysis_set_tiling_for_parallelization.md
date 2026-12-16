# Tile the analyzed regions for parallel processing

Chooses a window width that splits the analyzed regions into about
`total.tiles` windows, a multiple of the number of cores, then tiles
them with
[`analysis_set_tiling()`](https://jluquette.github.io/r-scan2/reference/analysis_set_tiling.md).
`analysis_set_tiling_for_parallelization()` uses the object's analysis
regions; the `_helper()` form takes any
[GenomicRanges::GRanges](https://rdrr.io/pkg/GenomicRanges/man/GRanges-class.html).

## Usage

``` r
analysis_set_tiling_for_parallelization(
  object,
  total.tiles = 300,
  min.tile.width = 1e+05,
  n.cores = scan2_threads(),
  quiet = FALSE
)

analysis_set_tiling_for_parallelization_helper(
  regions,
  total.tiles = 300,
  min.tile.width = 1e+05,
  n.cores = scan2_threads(),
  quiet = FALSE
)
```

## Arguments

- object:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object.

- total.tiles:

  Target total number of windows.

- min.tile.width:

  Minimum window width in base pairs.

- n.cores:

  Number of cores the windows will be shared among. Defaults to option
  `scan2.threads`, else the number of workers in the current
  [`future::plan()`](https://future.futureverse.org/reference/plan.html).

- quiet:

  If `FALSE`, print the window schedule (as
  [`analysis_set_tiling()`](https://jluquette.github.io/r-scan2/reference/analysis_set_tiling.md)
  does), the windows per core and a summary of the window widths.

- regions:

  A
  [GenomicRanges::GRanges](https://rdrr.io/pkg/GenomicRanges/man/GRanges-class.html)
  of regions to tile.

## Value

A
[GenomicRanges::GRanges](https://rdrr.io/pkg/GenomicRanges/man/GRanges-class.html)
of windows, as from
[`analysis_set_tiling()`](https://jluquette.github.io/r-scan2/reference/analysis_set_tiling.md).

## Details

The number of windows per core is chosen so that the total is as close
as possible to `total.tiles` while each window stays at least
`min.tile.width` bases wide. Many windows per core keeps all cores busy
to the end and lets progress be reported; a minimum width keeps the
per-window overhead small, and matters because some steps read flanking
sequence around each window. If no number of windows per core satisfies
`min.tile.width`, one window per core is used. `total.tiles` is raised
to at least the number of chromosomes, since a window never spans two.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other genomes and regions:
[`analysis_set_tiling()`](https://jluquette.github.io/r-scan2/reference/analysis_set_tiling.md),
[`genome_string_to_chroms()`](https://jluquette.github.io/r-scan2/reference/genome_string_to_chroms.md),
[`genome_string_to_seqinfo_object()`](https://jluquette.github.io/r-scan2/reference/genome_string_to_seqinfo_object.md),
[`genome_string_to_tiling()`](https://jluquette.github.io/r-scan2/reference/genome_string_to_tiling.md),
[`get_gbp_by_genome()`](https://jluquette.github.io/r-scan2/reference/get_gbp_by_genome.md),
[`haploid_chroms()`](https://jluquette.github.io/r-scan2/reference/haploid_chroms.md)

## Examples

``` r
x <- make_scan(config.path=system.file("extdata", "legacy_tiny_config.yaml", package="scan2"))
tiles <- analysis_set_tiling_for_parallelization(x, n.cores=2, quiet=TRUE)
length(tiles)   # 2 Mb as 20 windows of 100 kb, 10 per core
#> [1] 20
```
