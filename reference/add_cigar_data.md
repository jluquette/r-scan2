# Add CIGAR operation counts to a SCAN2 object

A step of the SCAN2 pipeline: joins the single cell and bulk CIGAR
operation counts to every site of the object's table and computes the
indel and clipping rates (see
[`compute_cigar_scores()`](https://jluquette.github.io/r-scan2/reference/compute_cigar_scores.md)).
Followed by
[`compute_excess_cigar_scores()`](https://jluquette.github.io/r-scan2/reference/compute_excess_cigar_scores.md).

## Usage

``` r
add_cigar_data(object, sc.cigars.path, bulk.cigars.path, quiet = FALSE)

# S4 method for class 'SCAN2'
add_cigar_data(object, sc.cigars.path, bulk.cigars.path, quiet = FALSE)
```

## Arguments

- object:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object with its `gatk` table.

- sc.cigars.path, bulk.cigars.path:

  Paths to the single cell and bulk CIGAR count tables (see
  [`read_cigar_data()`](https://jluquette.github.io/r-scan2/reference/read_cigar_data.md)).

- quiet:

  If `FALSE`, report progress.

## Value

`object` with the count columns (`M.cigars`, `ID.cigars`, `HS.cigars`,
`other.cigars`, `dp.cigars` and the same with suffix `.bulk`) and the
rates added to its `gatk` table, and its `cigar.data` slot set to a
data.frame of the number of sites read from each table and the two
paths.

## Details

The CIGAR filters test whether the single cell has more indel (I/D) or
clipping (H/S) CIGAR operations at a site than the matched bulk, a sign
of misalignment. A somatic SNV only adds mismatches (M operations), so
the bulk and single cell profiles should agree; a somatic indel adds an
I or D operation the bulk lacks, so the indel CIGAR filter is not well
suited to indels, though it is still applied.

Only the object's `region` is read. Sites missing from a table get `NA`
counts. The object's table is changed by reference, so copies of the
object share the new columns.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other scan2 objects: building and pipeline steps:
[`SCAN2-class`](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md),
[`add_ab_fits()`](https://jluquette.github.io/r-scan2/reference/add_ab_fits.md),
[`add_binned_counts()`](https://jluquette.github.io/r-scan2/reference/add_binned_counts.md),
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
if (nzchar(Sys.which("tabix"))) {
    x <- example_scan2()
    f <- function(name) system.file("extdata", name, package="scan2")
    x <- add_cigar_data(x, f("legacy_tiny_sc_combined_4_files_cigars.tab.gz"),
        f("legacy_tiny_bulk_combined_4_files_cigars.tab.gz"), quiet=TRUE)
    x@cigar.data
}
#>   sc.sites bulk.sites
#> 1       93         93
#>                                                                                       sc.path
#> 1 /home/runner/work/_temp/Library/scan2/extdata/legacy_tiny_sc_combined_4_files_cigars.tab.gz
#>                                                                                       bulk.path
#> 1 /home/runner/work/_temp/Library/scan2/extdata/legacy_tiny_bulk_combined_4_files_cigars.tab.gz
```
