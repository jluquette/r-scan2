# Build the integrated table of all cells of an individual

Combines the GATK genotyping tables of all single cells and the bulk
with phasing, low mapping quality counts and the cross-sample panel into
one annotated table of every site, and marks somatic candidates and
germline training sites. This is the SCAN2 pipeline's table integration
step (`integrate_tables.R`); the table is shared by the analyses of all
cells.

## Usage

``` r
make_integrated_table(
  dummy.object,
  mmq60.tab,
  mmq1.tab,
  phased.vcf,
  panel = NULL,
  grs.for.parallelization = analysis_set_tiling_for_parallelization(dummy.object),
  quiet = TRUE,
  report.mem = FALSE
)
```

## Arguments

- dummy.object:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object with the configuration loaded but no single cell, from
  `make_scan(config.path=...)`. The integrated table covers all cells,
  so a cell-specific object makes no sense; but the sex must be right,
  since 1\|1 phased genotypes on haploid sex chromosomes are informative
  for training sites.

- mmq60.tab, mmq1.tab:

  Paths to the tabix-indexed GATK tables of all samples at minimum
  mapping quality 60 and 1. Their site columns are `chr`, `pos`,
  `dbsnp`, `refnt`, `altnt` and `mutsig`, the mutation signature channel
  from the bcftools +mutsigs plugin.

- phased.vcf:

  Path to the tabix-indexed phasing table of germline SNPs.

- panel:

  Optional path to the tabix-indexed cross-sample panel.

- grs.for.parallelization:

  [GenomicRanges::GRanges](https://rdrr.io/pkg/GenomicRanges/man/GRanges-class.html)
  of non-overlapping tiles: the sites read, and their order in the
  table.

- quiet:

  If `FALSE`, print messages from file reading.

- report.mem:

  Passed to
  [`perfcheck()`](https://jluquette.github.io/r-scan2/reference/perfcheck.md).

## Value

A list: `gatk`, the integrated
[data.table::data.table](https://rdrr.io/pkg/data.table/man/data.table.html)
(write it with
[`write_integrated_table()`](https://jluquette.github.io/r-scan2/reference/write_integrated_table.md)),
and `resampling.details`. An error if there are no somatic candidates,
e.g. because the bulk is too closely related to the single cells.

## Details

The high mapping quality GATK table is read over the tiles of
`grs.for.parallelization`, in tile order, and annotated with per-sample
counts, mutation type and signature channel, low mapping quality alt
reads in bulk, phasing, the cross-sample panel and somatic candidate
status (using the static filter parameters in `dummy.object`). All tiles
are annotated at once; the table is the one that annotating each tile
and joining them gives. Germline training sites are then resampled (see
[`gatk_resample_training_sites()`](https://jluquette.github.io/r-scan2/reference/gatk_resample_training_sites.md)).
The signature channels are read from the high mapping quality table's
`mutsig` column (see
[`annotate_gatk()`](https://jluquette.github.io/r-scan2/reference/annotate_gatk.md)).

With `mimic_legacy` set in the config, legacy annotation is used and the
random number generator is reset to Mersenne-Twister. Legacy resampling
was done one chromosome at a time, so the resampled training sites, and
scores that depend on them like CIGAR scores, only match the old
pipeline for a single-chromosome run.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other pipeline entry points:
[`combine_permutations()`](https://jluquette.github.io/r-scan2/reference/combine_permutations.md),
[`digest_depth_profile()`](https://jluquette.github.io/r-scan2/reference/digest_depth_profile.md),
[`join_phased_hsnps()`](https://jluquette.github.io/r-scan2/reference/join_phased_hsnps.md),
[`make_callable_regions()`](https://jluquette.github.io/r-scan2/reference/make_callable_regions.md),
[`make_permuted_mutations()`](https://jluquette.github.io/r-scan2/reference/make_permuted_mutations.md),
[`mutsig_rescue()`](https://jluquette.github.io/r-scan2/reference/mutsig_rescue.md),
[`perfcheck()`](https://jluquette.github.io/r-scan2/reference/perfcheck.md),
[`run_chunked_pipeline()`](https://jluquette.github.io/r-scan2/reference/run_pipeline.md),
[`single_thread_blas()`](https://jluquette.github.io/r-scan2/reference/single_thread_blas.md)

## Examples

``` r
if (FALSE) { # \dontrun{
# Takes a few minutes
f <- function(name) system.file("extdata", paste0("legacy_tiny_", name), package="scan2")
dummy <- make_scan(config.path=f("config.yaml"))
it <- make_integrated_table(dummy, mmq60.tab=f("mmq60.tab.gz"), mmq1.tab=f("mmq1.tab.gz"),
    phased.vcf=f("phase_info.tab.gz"), panel=f("cross_sample_panel.tab.gz"),
    grs.for.parallelization=analysis_set_tiling_for_parallelization(dummy, n.cores=1))
out <- tempfile()
write_integrated_table(inttab=it$gatk, out.tab=out, out.tab.gz=paste0(out, ".gz"))
} # }
```
