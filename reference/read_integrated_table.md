# Read the integrated table into a SCAN2 object

First step of the SCAN2 analysis of a single cell: reads the sites of
the integrated table (made by
[`make_integrated_table()`](https://jluquette.github.io/r-scan2/reference/make_integrated_table.md))
into the object's `@gatk` table, keeping the read counts of this
object's single cell only.

## Usage

``` r
read_integrated_table(object, path, quiet = FALSE)

# S4 method for class 'SCAN2'
read_integrated_table(object, path, quiet = FALSE)
```

## Arguments

- object:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object, usually fresh from
  [`make_scan()`](https://jluquette.github.io/r-scan2/reference/make_scan.md).

- path:

  Path to the bgzipped, tabix-indexed integrated table.

- quiet:

  If `TRUE`, print no progress messages.

## Value

`object` with `@gatk` and `@integrated.table.path` filled. An error if
the table has duplicate sites (same chromosome, position, reference and
alt allele), which indicates a bug.

## Details

Only sites within the object's `@region` are read; all sites if it is
`NULL`. Reading and annotation are done by
[`read_and_annotate_integrated_table()`](https://jluquette.github.io/r-scan2/reference/read_and_annotate_integrated_table.md),
which adds the single cell's depth (`dp`), alt allele fraction (`af`)
and per-haplotype read counts. The path is stored in
`@integrated.table.path` because later steps read germline sites from it
again (see
[`compute_ab_estimates()`](https://jluquette.github.io/r-scan2/reference/compute_ab_estimates.md)).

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
[`parse_static_filter_params()`](https://jluquette.github.io/r-scan2/reference/parse_static_filter_params.md),
[`read_and_annotate_integrated_table()`](https://jluquette.github.io/r-scan2/reference/read_and_annotate_integrated_table.md),
[`read_config()`](https://jluquette.github.io/r-scan2/reference/read_config.md),
[`update_static_filter_params()`](https://jluquette.github.io/r-scan2/reference/update_static_filter_params.md)

## Examples

``` r
x <- make_scan(config.path=system.file("extdata", "legacy_tiny_config.yaml", package="scan2"),
    single.cell="h25", region=GenomicRanges::GRanges("22:30000000-30999999"))
x <- read_integrated_table(x, quiet=TRUE,
    path=system.file("extdata", "legacy_tiny_production_integrated_table.tab.gz",
        package="scan2"))
x@gatk[1:3, .(chr, pos, refnt, altnt, muttype, scref, scalt, dp, af)]
#> Key: <chr, pos, refnt, altnt>
#>       chr      pos  refnt  altnt muttype scref scalt    dp        af
#>    <char>    <int> <char> <char>  <char> <int> <int> <int>     <num>
#> 1:     22 30001447      G      A     snv    12    12    24 0.5000000
#> 2:     22 30002130      G      A     snv    10    10    20 0.5000000
#> 3:     22 30002440      T      G     snv    18     9    27 0.3333333
```
