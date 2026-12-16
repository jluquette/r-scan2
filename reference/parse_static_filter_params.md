# Parse filter parameters and analysis regions from a configuration

Helpers of
[`make_scan()`](https://jluquette.github.io/r-scan2/reference/make_scan.md).
`parse_static_filter_params()` collects the static filter parameters for
SNVs and indels; `parse_analysis_regions_to_granges()` turns the
configuration's analysis regions into ranges.

## Usage

``` r
parse_static_filter_params(config)

parse_analysis_regions_to_granges(config)
```

## Arguments

- config:

  A parsed configuration list (see
  [`read_config()`](https://jluquette.github.io/r-scan2/reference/read_config.md)).

## Value

`parse_static_filter_params()`: a list with elements `snv` and `indel`,
each a named list of parameters. A setting missing from the
configuration is `NULL`.

`parse_analysis_regions_to_granges()`: a
[GenomicRanges::GRanges](https://rdrr.io/pkg/GenomicRanges/man/GRanges-class.html)
with the genome's Seqinfo.

## Details

`parse_static_filter_params()` reads the settings
`<muttype>_min_sc_alt`, `_min_sc_dp`, `_max_bulk_alt`, `_max_bulk_af`,
`_max_bulk_binom_prob`, `_min_bulk_dp`, `_exclude_dbsnp`,
`_cigar_id_score_quantile_cutoff` and `_cigar_hs_score_quantile_cutoff`
(as `cg.id.q` and `cg.hs.q`). It adds four cross-sample panel parameters
that cannot be set in the configuration: `panel.use` (`FALSE` for SNVs,
`TRUE` for indels), `panel.allow.missing=TRUE` (a site absent from the
panel passes), `panel.max.unique.donors=1` and `panel.max.out=2`. Change
them with
[`update_static_filter_params()`](https://jluquette.github.io/r-scan2/reference/update_static_filter_params.md).

`parse_analysis_regions_to_granges()` parses `analysis_regions`, a
vector of GATK-style intervals `chrom:start-end` (1-based, both ends
inclusive), and merges overlapping and adjacent ones with
[`GenomicRanges::reduce()`](https://rdrr.io/pkg/IRanges/man/inter-range-methods.html).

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
[`concat()`](https://jluquette.github.io/r-scan2/reference/concat.md),
[`get_rscan2_version()`](https://jluquette.github.io/r-scan2/reference/get_rscan2_version.md),
[`make_scan()`](https://jluquette.github.io/r-scan2/reference/make_scan.md),
[`read_and_annotate_integrated_table()`](https://jluquette.github.io/r-scan2/reference/read_and_annotate_integrated_table.md),
[`read_config()`](https://jluquette.github.io/r-scan2/reference/read_config.md),
[`read_integrated_table()`](https://jluquette.github.io/r-scan2/reference/read_integrated_table.md),
[`update_static_filter_params()`](https://jluquette.github.io/r-scan2/reference/update_static_filter_params.md)

## Examples

``` r
cfg <- read_config(system.file("extdata", "legacy_tiny_config.yaml", package="scan2"))
str(parse_static_filter_params(cfg)$snv)
#> List of 13
#>  $ min.sc.alt             : int 2
#>  $ min.sc.dp              : int 6
#>  $ max.bulk.alt           : int 0
#>  $ max.bulk.af            : int 1
#>  $ max.bulk.binom.prob    : int 1
#>  $ min.bulk.dp            : int 11
#>  $ exclude.dbsnp          : logi TRUE
#>  $ cg.id.q                : num 0.05
#>  $ cg.hs.q                : num 0.05
#>  $ panel.use              : logi FALSE
#>  $ panel.allow.missing    : logi TRUE
#>  $ panel.max.unique.donors: num 1
#>  $ panel.max.out          : num 2
parse_analysis_regions_to_granges(cfg)
#> GRanges object with 1 range and 0 metadata columns:
#>       seqnames            ranges strand
#>          <Rle>         <IRanges>  <Rle>
#>   [1]       22 30000000-31999999      *
#>   -------
#>   seqinfo: 297 sequences (1 circular) from GRCh37.p13 genome
```
