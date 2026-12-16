# Create an empty SCAN2 object

Creates a
[SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
object for one single cell from a SCAN2 configuration. The object holds
the configuration, sample names, genome and filter parameters, but no
data: the pipeline steps (see
[`run_pipeline()`](https://jluquette.github.io/r-scan2/reference/run_pipeline.md))
add the data.

## Usage

``` r
make_scan(
  config,
  config.path,
  single.cell = "NOT_SPECIFIED_BY_USER",
  region = NULL,
  pipeline.version = NA,
  pipeline.buildnum = NA,
  pipeline.githash = NA
)
```

## Arguments

- config:

  A parsed configuration list, e.g. from
  [`read_config()`](https://jluquette.github.io/r-scan2/reference/read_config.md)
  or the `@config` slot of another SCAN2 object.

- config.path:

  Path to the YAML configuration file.

- single.cell:

  Sample name of the single cell to analyse. The default placeholder is
  only useful for objects that are not tied to one cell, e.g. when
  building the integrated table.

- region:

  A
  [GenomicRanges::GRanges](https://rdrr.io/pkg/GenomicRanges/man/GRanges-class.html)
  restricting the object to part of the genome (a chunk for parallel
  processing), or `NULL` for no restriction.

- pipeline.version, pipeline.buildnum, pipeline.githash:

  Version, build number and git hash of the SCAN2 Snakemake pipeline
  that prepared the input, stored in `@pipeline.version`.

## Value

A [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
object with all data slots `NULL`. An error if both `config` and
`config.path` are given or the genome is not supported.

## Details

Give exactly one of `config` and `config.path`. The genome must be one
of those supported by
[`genome_string_to_seqinfo_object()`](https://jluquette.github.io/r-scan2/reference/genome_string_to_seqinfo_object.md).
The amplification method is looked up for `single.cell` in the
configuration's `amplification` list; it is `"UNKNOWN"` if absent.
Static filter parameters and analysis regions are parsed from the
configuration by
[`parse_static_filter_params()`](https://jluquette.github.io/r-scan2/reference/parse_static_filter_params.md)
and
[`parse_analysis_regions_to_granges()`](https://jluquette.github.io/r-scan2/reference/parse_static_filter_params.md).

The SCAN2 pipeline makes one object per parallel chunk, with `region`
set to the chunk, and joins them with
[`concat()`](https://jluquette.github.io/r-scan2/reference/concat.md).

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
[`parse_static_filter_params()`](https://jluquette.github.io/r-scan2/reference/parse_static_filter_params.md),
[`read_and_annotate_integrated_table()`](https://jluquette.github.io/r-scan2/reference/read_and_annotate_integrated_table.md),
[`read_config()`](https://jluquette.github.io/r-scan2/reference/read_config.md),
[`read_integrated_table()`](https://jluquette.github.io/r-scan2/reference/read_integrated_table.md),
[`update_static_filter_params()`](https://jluquette.github.io/r-scan2/reference/update_static_filter_params.md)

## Examples

``` r
x <- make_scan(config.path=system.file("extdata", "legacy_tiny_config.yaml", package="scan2"),
    single.cell="h25")
c(x@single.cell, x@bulk, x@genome.string, x@sex, x@amplification)
#> [1] "h25"    "hunamp" "hs37d5" "female" "MDA"   
is.null(x@gatk)   # no data yet
#> [1] TRUE

# A chunk covering 1 Mb, made from the configuration of an existing object
chunk <- make_scan(config=x@config, single.cell="h25",
    region=GenomicRanges::GRanges("22:30000000-30999999"))
chunk@region
#> GRanges object with 1 range and 0 metadata columns:
#>       seqnames            ranges strand
#>          <Rle>         <IRanges>  <Rle>
#>   [1]       22 30000000-30999999      *
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome; no seqlengths
```
