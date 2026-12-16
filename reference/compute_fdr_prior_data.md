# Estimate the data for FDR priors

Compares the allele fractions of somatic candidates with those of
germline heterozygous sites, at each depth, to estimate how many
candidates are true mutations and how many are artifacts. These
estimates are the priors (`nt`, `na`) that
[`compute_fdr()`](https://jluquette.github.io/r-scan2/reference/compute_fdr.md)
assigns to each site.

## Usage

``` r
compute_fdr_prior_data(object, mode = c("legacy", "new"), quiet = FALSE)

# S4 method for class 'SCAN2'
compute_fdr_prior_data(object, mode = c("legacy", "new"), quiet = FALSE)
```

## Arguments

- object:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object with static filters computed
  ([`compute_static_filters()`](https://jluquette.github.io/r-scan2/reference/compute_static_filters.md)).

- mode:

  `"legacy"` (the default) or `"new"`; see Details. The SCAN2 pipeline
  uses `"new"` unless the configuration sets `mimic_legacy`.

- quiet:

  If `TRUE`, print no progress messages.

## Value

`object` with `@fdr.prior.data` set to a list with elements `snv` and
`indel` (the lists returned by
[`compute_fdr_prior_data_for_candidates()`](https://jluquette.github.io/r-scan2/reference/compute_fdr_prior_data_for_candidates.md),
including the tables `nt.tab` and `na.tab` by depth and allele fraction
bin) and `mode`. An error if a required slot is empty or the static
filters have not been computed.

## Details

The comparison is done separately for SNVs and indels by
[`compute_fdr_prior_data_for_candidates()`](https://jluquette.github.io/r-scan2/reference/compute_fdr_prior_data_for_candidates.md),
with a fixed random seed. It needs all candidates in the analysis, so it
must be run on a whole object, not a chunk; a warning is given if the
object's `@region` does not cover all analysis regions.

Candidates and germline sites are chosen by `mode`:

- `"new"`: candidates are sites with `somatic.candidate` that pass the
  minimum single cell alt read and depth filters; germline sites are
  training sites passing the same filters and the minimum bulk depth.
  Each mutation type uses its own filter parameters.

- `"legacy"`: reproduces the original SCAN2 selection of candidates by
  bulk genotype, bulk alt reads, dbSNP, single cell alt reads and depth
  filters. As in the original, the SNV parameters are used for indels
  too.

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
x <- example_scan2()
# data.table::copy() keeps the example object unchanged
y <- compute_fdr_prior_data(data.table::copy(x), mode="new", quiet=TRUE)
y@fdr.prior.data$snv[c("candidates.used", "hsnps.used", "burden")]
#> $candidates.used
#> [1] 17
#> 
#> $hsnps.used
#> [1] 617
#> 
#> $burden
#> [1] 0 1
#> 
```
