# Sequence information for a supported genome

Returns the chromosome names, lengths and circularity for a genome, from
a copy distributed with scan2, so that no internet connection is needed.

## Usage

``` r
genome_string_to_seqinfo_object(
  genome = c("hs37d5", "hg38", "mm10"),
  update = FALSE
)
```

## Arguments

- genome:

  Genome string: one of `"hs37d5"`, `"hg38"` or `"mm10"`.

- update:

  If `TRUE`, fetch the Seqinfo again from NCBI or UCSC and overwrite the
  copy in the installed scan2 package. Needs internet access and write
  access to the package's installation directory. This is intended: it
  lets an installation pick up current Seqinfo when another Bioconductor
  package has been updated and no longer matches the copy shipped with
  scan2.

## Value

A
[GenomeInfoDb::Seqinfo](https://rdrr.io/pkg/Seqinfo/man/Seqinfo-class.html)
object.

## Details

The copies were fetched with `GenomeInfoDb::Seqinfo(genome=...)` using
the assembly names GRCh37.p13 (for hs37d5), hg38 and mm10. They can
differ slightly from the Seqinfo of a BSgenome package, because NCBI and
UCSC do not update their records in step with Bioconductor. In
particular, the hs37d5 copy is the GRCh37.p13 assembly: it has the
GRCh37 patch contigs but not hs37d5's unplaced contigs, EBV (NC_007605)
or decoy (hs37d5).

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other genomes and regions:
[`analysis_set_tiling()`](https://jluquette.github.io/r-scan2/reference/analysis_set_tiling.md),
[`analysis_set_tiling_for_parallelization()`](https://jluquette.github.io/r-scan2/reference/analysis_set_tiling_for_parallelization.md),
[`genome_string_to_chroms()`](https://jluquette.github.io/r-scan2/reference/genome_string_to_chroms.md),
[`genome_string_to_tiling()`](https://jluquette.github.io/r-scan2/reference/genome_string_to_tiling.md),
[`get_gbp_by_genome()`](https://jluquette.github.io/r-scan2/reference/get_gbp_by_genome.md),
[`haploid_chroms()`](https://jluquette.github.io/r-scan2/reference/haploid_chroms.md)

## Examples

``` r
sqi <- genome_string_to_seqinfo_object("hs37d5")
sqi[c("1", "22", "X")]
#> Seqinfo object with 3 sequences from GRCh37.p13 genome:
#>   seqnames seqlengths isCircular     genome
#>   1         249250621      FALSE GRCh37.p13
#>   22         51304566      FALSE GRCh37.p13
#>   X         155270560      FALSE GRCh37.p13
```
