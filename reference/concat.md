# Join chunked SCAN2 objects

Joins
[SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
objects that each cover one chunk of the genome for the same single cell
into one object. The SCAN2 pipeline processes chunks in parallel and
joins them with `do.call(concat, chunks)`.

## Usage

``` r
concat(...)

# S4 method for class 'SCAN2'
concat(...)
```

## Arguments

- ...:

  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  objects, one per chunk.

## Value

A [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
object covering all chunks. An error if no objects are given or the
chunks are inconsistent.

## Details

The result is a new object made by
[`make_scan()`](https://jluquette.github.io/r-scan2/reference/make_scan.md)
from the first chunk's configuration, with `@region` the union of the
chunks' regions and the `@gatk` tables stacked in the order given. The
chunks must not overlap; this is not checked.

The genome, sample names, static filter parameters, CIGAR data paths,
CIGAR score cutoffs, FDR prior data and allele balance fits must be the
same in every chunk, or `concat()` stops. These are taken from the first
chunk; site counts in `@cigar.data`, `@excess.cigar.scores`, `@fdr`,
`@ab.estimates` and `@mut.models` are summed. Slots filled only by
whole-genome steps (call results, depth profile, binned counts, burden,
sensitivity) and `@integrated.table.path` are not carried over.

The result is always a copy, even for one chunk: data.tables returned
from forked parallel workers cannot be updated by reference, so the
pipeline relies on `concat()` to make fresh ones.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other scan2 objects: building and pipeline steps:
[`SCAN2-class`](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md),
[`add_ab_fits()`](https://jluquette.github.io/r-scan2/reference/add_ab_fits.md),
[`add_binned_counts()`](https://jluquette.github.io/r-scan2/reference/add_binned_counts.md),
[`add_cigar_data()`](https://jluquette.github.io/r-scan2/reference/add_cigar_data.md),
[`add_depth_profile()`](https://jluquette.github.io/r-scan2/reference/add_depth_profile.md),
[`add_sensitivity_covariates()`](https://jluquette.github.io/r-scan2/reference/add_sensitivity_covariates.md),
[`call_mutations()`](https://jluquette.github.io/r-scan2/reference/call_mutations.md),
[`compute_ab_estimates()`](https://jluquette.github.io/r-scan2/reference/compute_ab_estimates.md),
[`compute_ab_fits()`](https://jluquette.github.io/r-scan2/reference/compute_ab_fits.md),
[`compute_excess_cigar_scores()`](https://jluquette.github.io/r-scan2/reference/compute_excess_cigar_scores.md),
[`compute_fdr()`](https://jluquette.github.io/r-scan2/reference/compute_fdr.md),
[`compute_fdr_prior_data()`](https://jluquette.github.io/r-scan2/reference/compute_fdr_prior_data.md),
[`compute_models()`](https://jluquette.github.io/r-scan2/reference/compute_models.md),
[`compute_mutburden()`](https://jluquette.github.io/r-scan2/reference/compute_mutburden.md),
[`compute_sensitivity_models()`](https://jluquette.github.io/r-scan2/reference/compute_sensitivity_models.md),
[`compute_static_filters()`](https://jluquette.github.io/r-scan2/reference/compute_static_filters.md),
[`get_rscan2_version()`](https://jluquette.github.io/r-scan2/reference/get_rscan2_version.md),
[`make_scan()`](https://jluquette.github.io/r-scan2/reference/make_scan.md),
[`parse_static_filter_params()`](https://jluquette.github.io/r-scan2/reference/parse_static_filter_params.md),
[`read_and_annotate_integrated_table()`](https://jluquette.github.io/r-scan2/reference/read_and_annotate_integrated_table.md),
[`read_config()`](https://jluquette.github.io/r-scan2/reference/read_config.md),
[`read_integrated_table()`](https://jluquette.github.io/r-scan2/reference/read_integrated_table.md),
[`update_static_filter_params()`](https://jluquette.github.io/r-scan2/reference/update_static_filter_params.md)

## Examples

``` r
cfg <- system.file("extdata", "legacy_tiny_config.yaml", package="scan2")
int.tab <- system.file("extdata", "legacy_tiny_production_integrated_table.tab.gz",
    package="scan2")
chunks <- lapply(c("22:30000000-30999999", "22:31000000-31999999"), function(r) {
    chunk <- make_scan(config.path=cfg, single.cell="h25",
        region=GenomicRanges::GRanges(r))
    read_integrated_table(chunk, path=int.tab, quiet=TRUE)
})
sapply(chunks, function(chunk) nrow(chunk@gatk))
#> [1] 1055 1395
x <- do.call(concat, chunks)
nrow(x@gatk)
#> [1] 2450
x@region
#> GRanges object with 1 range and 0 metadata columns:
#>       seqnames            ranges strand
#>          <Rle>         <IRanges>  <Rle>
#>   [1]       22 30000000-31999999      *
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome; no seqlengths
```
