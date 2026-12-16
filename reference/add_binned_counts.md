# Add binned read counts to a SCAN2 object

Loads the number of reads in genomic bins for the single cell and the
bulk, with each bin's GC content. Binned counts are used for copy number
profiles and to measure amplification uniformity (MAPD; see
[`summarize_mapd()`](https://jluquette.github.io/r-scan2/reference/summarize_gatk.md)).

## Usage

``` r
add_binned_counts(object, sc.path, bulk.path, gc.path)

# S4 method for class 'SCAN2'
add_binned_counts(object, sc.path, bulk.path, gc.path)
```

## Arguments

- object:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object.

- sc.path, bulk.path:

  Paths to bgzipped, tabix-indexed tables of read counts per bin for the
  single cell and the bulk, with columns `chr`, `start`, `end` and
  `count`.

- gc.path:

  Path to a bgzipped, tabix-indexed table of the same bins with columns
  `chr`, `start`, `end` and `GC`.

## Value

`object` with `@binned.counts` set to a list of two
[data.table::data.table](https://rdrr.io/pkg/data.table/man/data.table.html)s,
`sc` and `bulk`, with columns `chr`, `start`, `end`, `count` and `GC`.

## Details

Both count files are read with
[`read_binned_counts()`](https://jluquette.github.io/r-scan2/reference/read_binned_counts.md),
which joins them to the GC content table by `chr`, `start` and `end`.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other scan2 objects: building and pipeline steps:
[`SCAN2-class`](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md),
[`add_ab_fits()`](https://jluquette.github.io/r-scan2/reference/add_ab_fits.md),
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
[`parse_static_filter_params()`](https://jluquette.github.io/r-scan2/reference/parse_static_filter_params.md),
[`read_and_annotate_integrated_table()`](https://jluquette.github.io/r-scan2/reference/read_and_annotate_integrated_table.md),
[`read_config()`](https://jluquette.github.io/r-scan2/reference/read_config.md),
[`read_integrated_table()`](https://jluquette.github.io/r-scan2/reference/read_integrated_table.md),
[`update_static_filter_params()`](https://jluquette.github.io/r-scan2/reference/update_static_filter_params.md)

## Examples

``` r
x <- make_scan(config.path=system.file("extdata", "legacy_tiny_config.yaml", package="scan2"),
    single.cell="h25")
x <- add_binned_counts(x,
    sc.path=system.file("extdata", "legacy_tiny_sc_binned_counts.tab.gz", package="scan2"),
    bulk.path=system.file("extdata", "legacy_tiny_bulk_binned_counts.tab.gz", package="scan2"),
    gc.path=system.file("extdata", "legacy_tiny_gc_content_bins.tab.gz", package="scan2"))
head(x@binned.counts$sc)
#>       chr    start      end count       GC
#>    <char>    <int>    <int> <int>    <num>
#> 1:     22        0 16199761  1006 0.003882
#> 2:     22 16199761 16300002   465 0.428537
#> 3:     22 16300002 16343859   305 0.422966
#> 4:     22 16343859 16345144    24 0.361089
#> 5:     22 16345144 16347152    36 0.326693
#> 6:     22 16347152 16349466    68 0.345722
```
