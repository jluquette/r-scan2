# Add the depth profile to a SCAN2 object

Loads the joint single cell and bulk sequencing depth table, which
counts genome positions at each pair of depths. It is used to find the
number of base pairs where mutations could be called, for mutation
burden
([`compute_mutburden()`](https://jluquette.github.io/r-scan2/reference/compute_mutburden.md))
and mean coverage.

## Usage

``` r
add_depth_profile(object, depth.path)

# S4 method for class 'SCAN2'
add_depth_profile(object, depth.path)
```

## Arguments

- object:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object.

- depth.path:

  Path to an `.rda` file containing three objects: `dptab`, a table of
  autosomal positions with single cell depth in rows and bulk depth in
  columns; `dptabs.sex`, a list of such tables, one per sex chromosome;
  and `clamp.dp`, the depth at which both are capped.

## Value

`object` with `@depth.profile` set to a list of the three. An error if
the file lacks any of them.

## Details

The SCAN2 Snakemake pipeline makes the file with
[`digest_depth_profile()`](https://jluquette.github.io/r-scan2/reference/digest_depth_profile.md).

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
x <- add_depth_profile(x,
    depth.path=system.file("extdata", "legacy_tiny_sc_dptab.rda", package="scan2"))
x@depth.profile$dptab[1:4, 1:4]
#>    V2
#> V1     0    1    2    3
#>   0 3862  154  162   49
#>   1  929   96  118   58
#>   2  912   55   12  140
#>   3  691   39   24   61
mean_coverage(x)
#> single.cell        bulk 
#>    39.84669    45.16959 
```
