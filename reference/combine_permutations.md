# Combine permutations across cells

Loads the permutation files of several cells and merges them by
permutation number: permutation `i` of the result holds permutation `i`
of every cell, as one sorted
[GenomicRanges::GRanges](https://rdrr.io/pkg/GenomicRanges/man/GRanges-class.html).
The result is the null set for testing enrichment of a group of cells'
mutations. Used by the SCAN2 pipeline step `combine_permutations.R`.

## Usage

``` r
combine_permutations(perm.files, genome.string, report.mem = TRUE)
```

## Arguments

- perm.files:

  Paths to `.rda` files, each holding one cell's
  [`make_permuted_mutations()`](https://jluquette.github.io/r-scan2/reference/make_permuted_mutations.md)
  result.

- genome.string:

  Genome string, for the Seqinfo of the result.

- report.mem:

  Passed to
  [`perfcheck()`](https://jluquette.github.io/r-scan2/reference/perfcheck.md).

## Value

A list: `seed.info`, a data.frame of the sample, file and seeds used for
each file, and `zperml`, a
[GenomicRanges::GRangesList](https://rdrr.io/pkg/GenomicRanges/man/GRangesList-class.html)
with one element per permutation, each with metadata columns `mutsig`
and `perm.id`. An error if the files hold different numbers of
permutations.

## Details

To join chunks of one cell's permutations, use
[`concat_perms()`](https://jluquette.github.io/r-scan2/reference/concat_perms.md)
instead. All files must contain the same number of permutations. Memory
use can be large (about 5 GB for the 52 neurons of the PTA paper)
because the data are copied to each worker.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other pipeline entry points:
[`digest_depth_profile()`](https://jluquette.github.io/r-scan2/reference/digest_depth_profile.md),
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
# Needs permutation files made by the pipeline
p <- combine_permutations(c("cell1_perms.rda", "cell2_perms.rda"),
    genome.string="hs37d5")
p$zperml
} # }
```
