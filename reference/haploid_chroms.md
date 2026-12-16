# Chromosome sets of a SCAN2 analysis

`get_autosomes()` and `get_sex_chroms()` return the autosomes and sex
chromosomes that the analysis covers: those of the genome that appear in
the object's analysis regions. `haploid_chroms()` returns the
chromosomes that are haploid in the sample: X and Y for a male, none for
a female.

## Usage

``` r
haploid_chroms(object)

get_autosomes(object)

get_sex_chroms(object)
```

## Arguments

- object:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object.

## Value

A character vector of chromosome names. `get_autosomes()` and
`get_sex_chroms()` return `character(0)` when the analysis covers none;
`haploid_chroms()` returns `NULL` for a female.

## Details

`haploid_chroms()` depends only on the genome and the sample's sex, not
on the analysis regions.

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
[`get_gbp_by_genome()`](https://jluquette.github.io/r-scan2/reference/get_gbp_by_genome.md)

## Examples

``` r
x <- make_scan(config.path=system.file("extdata", "legacy_tiny_config.yaml", package="scan2"))
get_autosomes(x)    # the tiny test set covers part of chromosome 22
#> [1] "22"
get_sex_chroms(x)
#> character(0)
haploid_chroms(x)   # a female sample
#> NULL
```
