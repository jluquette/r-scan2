# Chromosome names of a genome, by group

Returns the names of the autosomes, sex chromosomes or circular
chromosomes of a genome, in the genome's own naming style (`"22"` for
hs37d5, `"chr22"` for hg38 and mm10).

## Usage

``` r
genome_string_to_chroms(
  genome,
  sqi = genome_string_to_seqinfo_object(genome),
  group = c("auto", "sex", "circular", "all")
)
```

## Arguments

- genome:

  Genome string: one of `"hs37d5"`, `"hg38"` or `"mm10"`.

- sqi:

  The genome's Seqinfo, used only to determine the naming style.

- group:

  Which chromosomes: `"auto"` (autosomes), `"sex"` (X and Y),
  `"circular"` (the mitochondrial genome) or `"all"`.

## Value

A character vector of chromosome names, from
[`GenomeInfoDb::extractSeqlevelsByGroup()`](https://rdrr.io/pkg/GenomeInfoDb/man/seqlevelsStyle.html).

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other genomes and regions:
[`analysis_set_tiling()`](https://jluquette.github.io/r-scan2/reference/analysis_set_tiling.md),
[`analysis_set_tiling_for_parallelization()`](https://jluquette.github.io/r-scan2/reference/analysis_set_tiling_for_parallelization.md),
[`genome_string_to_seqinfo_object()`](https://jluquette.github.io/r-scan2/reference/genome_string_to_seqinfo_object.md),
[`genome_string_to_tiling()`](https://jluquette.github.io/r-scan2/reference/genome_string_to_tiling.md),
[`get_gbp_by_genome()`](https://jluquette.github.io/r-scan2/reference/get_gbp_by_genome.md),
[`haploid_chroms()`](https://jluquette.github.io/r-scan2/reference/haploid_chroms.md)

## Examples

``` r
genome_string_to_chroms("hs37d5", group="sex")
#> [1] "X" "Y"
genome_string_to_chroms("hg38", group="auto")
#>  [1] "chr1"  "chr2"  "chr3"  "chr4"  "chr5"  "chr6"  "chr7"  "chr8"  "chr9" 
#> [10] "chr10" "chr11" "chr12" "chr13" "chr14" "chr15" "chr16" "chr17" "chr18"
#> [19] "chr19" "chr20" "chr21" "chr22"
```
