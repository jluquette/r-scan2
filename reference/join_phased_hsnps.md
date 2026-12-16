# Join bulk-called sites to a VCF of pre-phased SNPs

Keeps the SNPs of a pre-phased VCF that were also called in the bulk.
This is an alternative to population phasing with SHAPEIT or Eagle when
phase is known in advance, e.g. strain-specific SNPs of crossbred mice
(as in Luquette et al. 2022) or phase from long reads. Used by the SCAN2
pipeline step `join_phased_hsnps.R`.

## Usage

``` r
join_phased_hsnps(
  dummy.object,
  bulk.called.vcf,
  hsnps.vcf,
  grs.for.parallelization = analysis_set_tiling_for_parallelization(dummy.object),
  quiet = TRUE,
  report.mem = FALSE
)
```

## Arguments

- dummy.object:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object with the configuration loaded; only used for the default
  chunks.

- bulk.called.vcf:

  Path to the tabix-indexed VCF of all sites called in bulk.

- hsnps.vcf:

  Path to the tabix-indexed VCF of phased SNPs, with a single phased
  genotype column.

- grs.for.parallelization:

  [GenomicRanges::GRanges](https://rdrr.io/pkg/GenomicRanges/man/GRanges-class.html)
  of chunks for parallel processing.

- quiet:

  If `FALSE`, print messages from file reading.

- report.mem:

  Passed to
  [`perfcheck()`](https://jluquette.github.io/r-scan2/reference/perfcheck.md).

## Value

A
[data.table::data.table](https://rdrr.io/pkg/data.table/man/data.table.html)
of the phased SNPs called in bulk, with VCF columns `chr`, `pos`,
`dbsnp`, `refnt`, `altnt`, `qual`, `filter`, `info`, `format` (`qual`,
`filter` and `info` set to `"."`, `format` to `"GT"`) and `phasedgt`.

## Details

Sites are matched on chromosome, position, ID, reference and alternate
allele. The work is done in chunks so that a large VCF such as dbSNP
(tens of GB) is never read whole; chunks with no bulk sites skip reading
the phased VCF.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other pipeline entry points:
[`combine_permutations()`](https://jluquette.github.io/r-scan2/reference/combine_permutations.md),
[`digest_depth_profile()`](https://jluquette.github.io/r-scan2/reference/digest_depth_profile.md),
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
# Needs the bulk VCF and a phased SNP VCF, not shipped with scan2
dummy <- make_scan(config.path="config.yaml")
phased <- join_phased_hsnps(dummy, bulk.called.vcf="bulk_called.vcf.gz",
    hsnps.vcf="phased_hsnps.vcf.gz")
} # }
```
