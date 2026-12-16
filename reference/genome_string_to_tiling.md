# Tile a whole genome into fixed-width windows

Splits the chromosomes of one group (autosomes, sex chromosomes, ...)
into windows of `tilewidth` base pairs. The last window of each
chromosome is shorter, ending at the chromosome's end.

## Usage

``` r
genome_string_to_tiling(
  genome = c("hs37d5", "hg38", "mm10"),
  tilewidth = 1e+07,
  group = c("auto", "sex", "circular", "all")
)
```

## Arguments

- genome:

  Genome string: one of `"hs37d5"`, `"hg38"` or `"mm10"`.

- tilewidth:

  Window width in base pairs.

- group:

  Which chromosomes: `"auto"` (autosomes), `"sex"` (X and Y),
  `"circular"` (the mitochondrial genome) or `"all"`.

## Value

A
[GenomicRanges::GRanges](https://rdrr.io/pkg/GenomicRanges/man/GRanges-class.html)
of windows, with the genome's Seqinfo restricted to the tiled
chromosomes.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

[`analysis_set_tiling()`](https://jluquette.github.io/r-scan2/reference/analysis_set_tiling.md)
to tile only the analyzed regions.

Other genomes and regions:
[`analysis_set_tiling()`](https://jluquette.github.io/r-scan2/reference/analysis_set_tiling.md),
[`analysis_set_tiling_for_parallelization()`](https://jluquette.github.io/r-scan2/reference/analysis_set_tiling_for_parallelization.md),
[`genome_string_to_chroms()`](https://jluquette.github.io/r-scan2/reference/genome_string_to_chroms.md),
[`genome_string_to_seqinfo_object()`](https://jluquette.github.io/r-scan2/reference/genome_string_to_seqinfo_object.md),
[`get_gbp_by_genome()`](https://jluquette.github.io/r-scan2/reference/get_gbp_by_genome.md),
[`haploid_chroms()`](https://jluquette.github.io/r-scan2/reference/haploid_chroms.md)

## Examples

``` r
genome_string_to_tiling("hs37d5", tilewidth=50e6, group="sex")
#> GRanges object with 6 ranges and 0 metadata columns:
#>       seqnames              ranges strand
#>          <Rle>           <IRanges>  <Rle>
#>   [1]        X          1-50000000      *
#>   [2]        X  50000001-100000000      *
#>   [3]        X 100000001-150000000      *
#>   [4]        X 150000001-155270560      *
#>   [5]        Y          1-50000000      *
#>   [6]        Y   50000001-59373566      *
#>   -------
#>   seqinfo: 2 sequences from GRCh37.p13 genome
```
