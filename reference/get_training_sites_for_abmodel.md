# Training SNPs for allele balance estimation

Returns the germline training SNPs that
[`compute_ab_estimates()`](https://jluquette.github.io/r-scan2/reference/compute_ab_estimates.md)
uses to estimate allele balance at the sites of a
[SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
object. For an object covering a chunk of the genome (`region` given),
SNPs around the chunk are read from the integrated table so that sites
near the chunk's edges have training SNPs on both sides.
`get_training_sites_for_abmodel_by_range()` does that reading.

## Usage

``` r
get_training_sites_for_abmodel_by_range(
  region,
  integrated.table.path,
  single.cell.id,
  flanks.to.try = 10^(5:8),
  quiet = FALSE
)

get_training_sites_for_abmodel(
  object,
  region,
  integrated.table.path = object@integrated.table.path,
  quiet = FALSE
)
```

## Arguments

- region:

  A
  [GenomicRanges::GRanges](https://rdrr.io/pkg/GenomicRanges/man/GRanges-class.html)
  with a single interval, or `NULL` to take the training SNPs from
  `object`'s table.

- integrated.table.path, seqinfo:

  Path to the integrated table and the genome's Seqinfo. `seqinfo` is
  not used.

- single.cell.id:

  Name of the single cell.

- flanks.to.try:

  Flank sizes to try, in base pairs, in order.

- quiet:

  If `FALSE`, report each attempt.

- object:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object with its `gatk` table.

## Value

A
[data.table::data.table](https://rdrr.io/pkg/data.table/man/data.table.html)
of training SNPs (SNVs with `training.site == TRUE`) with the single
cell's read counts, `dp`, `af`, `phased.hap1` and `phased.hap2` (see
[`read_training_hsnps()`](https://jluquette.github.io/r-scan2/reference/read_and_annotate_integrated_table.md)).
`get_training_sites_for_abmodel_by_range()` returns what it found with
the largest flank if no flank gives 2 SNPs;
`get_training_sites_for_abmodel()` then stops, unless the object has no
sites at all.

## Details

The flanks in `flanks.to.try` (100 kb, 1, 10 and 100 Mb by default) are
tried in turn, and the first that gives at least 2 training SNPs is
used; leave-one-out estimates at a training SNP need another SNP. After
whole-genome amplification there is essentially no allele balance
information in SNPs more than 100 kb away, but some regions (hg38
contigs far from the phasing panel, the large short arms of acrocentric
chromosomes) have no training SNPs that close.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other allele balance model: estimates at candidate sites:
[`adjust_phase()`](https://jluquette.github.io/r-scan2/reference/adjust_phase.md),
[`approx_abmodel_covariance()`](https://jluquette.github.io/r-scan2/reference/approx_abmodel_covariance.md),
[`binomial_effect_on_correlation()`](https://jluquette.github.io/r-scan2/reference/binomial_effect_on_correlation.md),
[`compute_ab_given_sites_and_training_data()`](https://jluquette.github.io/r-scan2/reference/compute_ab_given_sites_and_training_data.md),
[`compute_nearest()`](https://jluquette.github.io/r-scan2/reference/compute_nearest.md),
[`find_nearest_germline()`](https://jluquette.github.io/r-scan2/reference/find_nearest_germline.md),
[`get_distance_distn()`](https://jluquette.github.io/r-scan2/reference/get_distance_distn.md),
[`resample_germline()`](https://jluquette.github.io/r-scan2/reference/resample_germline.md)

## Examples

``` r
x <- example_scan2()
nrow(get_training_sites_for_abmodel(x, region=NULL))
#> [1] 775
if (nzchar(Sys.which("tabix"))) {
    path <- system.file("extdata", "legacy_tiny_integrated_table.tab.gz", package="scan2")
    region <- GenomicRanges::GRanges("22", IRanges::IRanges(30500000, 30600000),
        seqinfo=x@genome.seqinfo)
    hsnps <- get_training_sites_for_abmodel_by_range(region, path,
        single.cell.id="h25", quiet=TRUE)
    range(hsnps$pos)   # 100 kb flanks added
}
#> [1] 30445008 30699086
```
