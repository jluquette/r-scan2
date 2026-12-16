# Diploid autosomal genome size, in billions of base pairs

The size of the genome that mutation burdens are extrapolated to: the
total length of the reference minus chrX, chrY and chrM, times two. It
is the default `dna.content.gbp` of
[`compute_mutburden()`](https://jluquette.github.io/r-scan2/reference/compute_mutburden.md).

## Usage

``` r
get_gbp_by_genome(object)
```

## Arguments

- object:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object. Only its genome is used.

## Value

The diploid size in billions of base pairs (Gbp). For an unsupported
genome, -1 with three warnings: a burden computed from it is
meaningless.

## Details

The sizes are fixed constants from the UCSC genome size statistics: hg19
(93 contigs, used for hs37d5), hg38 (455 contigs, including alternate
haplotypes) and mm10 (66 contigs). Every contig other than X, Y and M
counts as autosomal, including unplaced and unlocalized ones.

|        |             |
|--------|-------------|
| Genome | Gbp         |
| hs37d5 | 5.845001134 |
| hg38   | 5.992002452 |
| mm10   | 4.936158956 |

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other genomes and regions:
[`analysis_set_tiling()`](https://jluquette.github.io/r-scan2/reference/analysis_set_tiling.md),
[`analysis_set_tiling_for_parallelization()`](https://jluquette.github.io/r-scan2/reference/analysis_set_tiling_for_parallelization.md),
[`genome_string_to_chroms()`](https://jluquette.github.io/r-scan2/reference/genome_string_to_chroms.md),
[`genome_string_to_seqinfo_object()`](https://jluquette.github.io/r-scan2/reference/genome_string_to_seqinfo_object.md),
[`genome_string_to_tiling()`](https://jluquette.github.io/r-scan2/reference/genome_string_to_tiling.md),
[`haploid_chroms()`](https://jluquette.github.io/r-scan2/reference/haploid_chroms.md)

## Examples

``` r
x <- make_scan(config.path=system.file("extdata", "legacy_tiny_config.yaml", package="scan2"))
get_gbp_by_genome(x)
#> [1] 5.845001
```
