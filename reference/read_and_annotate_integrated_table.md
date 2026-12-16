# Read one single cell's sites from the integrated table

`read_and_annotate_integrated_table()` reads the integrated table for
one single cell and adds that cell's per-site depth, allele fraction and
haplotype read counts. It is used by
[`read_integrated_table()`](https://jluquette.github.io/r-scan2/reference/read_integrated_table.md).
`read_training_hsnps()` returns only the germline heterozygous SNPs used
to train the allele balance model, and is used to fit and apply that
model.

## Usage

``` r
read_and_annotate_integrated_table(
  path,
  sample.id,
  region = NULL,
  quiet = FALSE
)

read_training_hsnps(path, sample.id, region = NULL, quiet = FALSE)
```

## Arguments

- path:

  Path to the bgzipped, tabix-indexed integrated table.

- sample.id:

  Sample name of the single cell.

- region:

  A
  [GenomicRanges::GRanges](https://rdrr.io/pkg/GenomicRanges/man/GRanges-class.html)
  to read, or `NULL` for the whole table.

- quiet:

  If `TRUE`, print no progress messages.

## Value

A
[data.table::data.table](https://rdrr.io/pkg/data.table/man/data.table.html),
one row per site. `read_training_hsnps()` returns the rows with
`training.site == TRUE` and `muttype == "snv"`.

## Details

All site columns are read, but of the per-sample columns only those of
`sample.id`, which saves memory in projects with many cells. The columns
added are `dp = scalt + scref`, `af = scalt / dp` (`NaN` where `dp` is
0) and `phased.hap1`, `phased.hap2`: the single cell read counts of the
two haplotypes, from the phased genotype (`phased.gt`). The table is
keyed by `chr`, `pos`, `refnt`, `altnt`, with indexes on `muttype` and
`resampled.training.site`.

Training sites, resampled training sites and phasing are decided when
the integrated table is built, so they are the same for every cell.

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
[`read_config()`](https://jluquette.github.io/r-scan2/reference/read_config.md),
[`read_integrated_table()`](https://jluquette.github.io/r-scan2/reference/read_integrated_table.md),
[`update_static_filter_params()`](https://jluquette.github.io/r-scan2/reference/update_static_filter_params.md)

## Examples

``` r
int.tab <- system.file("extdata", "legacy_tiny_production_integrated_table.tab.gz",
    package="scan2")
region <- GenomicRanges::GRanges("22:30000000-30999999")
tab <- read_and_annotate_integrated_table(int.tab, sample.id="h25", region=region, quiet=TRUE)
tab[1:3, .(chr, pos, muttype, phased.gt, scref, scalt, dp, af, phased.hap1, phased.hap2)]
#>       chr      pos muttype phased.gt scref scalt    dp        af phased.hap1
#>    <char>    <int>  <char>    <char> <int> <int> <int>     <num>       <int>
#> 1:     22 30001447     snv       1|0    12    12    24 0.5000000          12
#> 2:     22 30002130     snv       1|0    10    10    20 0.5000000          10
#> 3:     22 30002440     snv       1|0    18     9    27 0.3333333           9
#>    phased.hap2
#>          <int>
#> 1:          12
#> 2:          10
#> 3:          18
hsnps <- read_training_hsnps(int.tab, sample.id="h25", region=region, quiet=TRUE)
nrow(hsnps)
#> [1] 297
```
