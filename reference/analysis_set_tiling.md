# Tile the analyzed regions into fixed-width windows

Splits the regions a SCAN2 analysis covers into windows of `tilewidth`
base pairs, for processing in chunks. `analysis_set_tiling()` tiles the
object's analysis regions; `analysis_set_tiling_helper()` tiles any
[GenomicRanges::GRanges](https://rdrr.io/pkg/GenomicRanges/man/GRanges-class.html).

## Usage

``` r
analysis_set_tiling(object, tilewidth = 1e+07, quiet = FALSE)

analysis_set_tiling_helper(regions, tilewidth = 1e+07, quiet = FALSE)
```

## Arguments

- object:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object.

- tilewidth:

  Maximum window width in base pairs.

- quiet:

  If `FALSE`, print the total size, the number of windows and the
  coordinates of every window.

- regions:

  A
  [GenomicRanges::GRanges](https://rdrr.io/pkg/GenomicRanges/man/GRanges-class.html)
  of regions to tile.

## Value

A
[GenomicRanges::GRanges](https://rdrr.io/pkg/GenomicRanges/man/GRanges-class.html)
of windows, with the Seqinfo of the input regions.

## Details

Each region is split into equal-width windows of at most `tilewidth`
bases (see
[`GenomicRanges::tile()`](https://rdrr.io/pkg/IRanges/man/IPosRanges-class.html)).
Windows never cross region boundaries. This works well for analysis sets
that are mostly contiguous, even small ones like the demo data, but
likely not for highly fragmented sets such as exomes.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

[`analysis_set_tiling_for_parallelization()`](https://jluquette.github.io/r-scan2/reference/analysis_set_tiling_for_parallelization.md)
to choose the window width from the number of cores;
[`genome_string_to_tiling()`](https://jluquette.github.io/r-scan2/reference/genome_string_to_tiling.md)
to tile a whole genome.

Other genomes and regions:
[`analysis_set_tiling_for_parallelization()`](https://jluquette.github.io/r-scan2/reference/analysis_set_tiling_for_parallelization.md),
[`genome_string_to_chroms()`](https://jluquette.github.io/r-scan2/reference/genome_string_to_chroms.md),
[`genome_string_to_seqinfo_object()`](https://jluquette.github.io/r-scan2/reference/genome_string_to_seqinfo_object.md),
[`genome_string_to_tiling()`](https://jluquette.github.io/r-scan2/reference/genome_string_to_tiling.md),
[`get_gbp_by_genome()`](https://jluquette.github.io/r-scan2/reference/get_gbp_by_genome.md),
[`haploid_chroms()`](https://jluquette.github.io/r-scan2/reference/haploid_chroms.md)

## Examples

``` r
x <- make_scan(config.path=system.file("extdata", "legacy_tiny_config.yaml", package="scan2"))
analysis_set_tiling(x, tilewidth=500e3)
#> Analysis set: 2.0 megabases over 4 tiles; target tilewidth=500000.
#> Detailed chunk schedule:
#>   Chunk   Chr      Start        End
#>       1    22   30000000   30499999
#>       2    22   30500000   30999999
#>       3    22   31000000   31499999
#>       4    22   31500000   31999999
#> GRanges object with 4 ranges and 0 metadata columns:
#>       seqnames            ranges strand
#>          <Rle>         <IRanges>  <Rle>
#>   [1]       22 30000000-30499999      *
#>   [2]       22 30500000-30999999      *
#>   [3]       22 31000000-31499999      *
#>   [4]       22 31500000-31999999      *
#>   -------
#>   seqinfo: 297 sequences (1 circular) from GRCh37.p13 genome
```
