# Compute the false discovery rate at every site

Assigns each site an estimated false discovery rate (FDR) for each of
the two artifact models: the expected fraction of artifacts among
candidate sites with the same depth and allele fraction that would pass
at this site's p-value.
[`call_mutations()`](https://jluquette.github.io/r-scan2/reference/call_mutations.md)
passes sites whose FDRs are below the target.

## Usage

``` r
compute_fdr(object, path, mode = c("legacy", "new"), quiet = FALSE)

# S4 method for class 'SCAN2'
compute_fdr(object, path, mode = c("legacy", "new"), quiet = FALSE)
```

## Arguments

- object:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object with mutation models
  ([`compute_models()`](https://jluquette.github.io/r-scan2/reference/compute_models.md))
  and FDR prior data
  ([`compute_fdr_prior_data()`](https://jluquette.github.io/r-scan2/reference/compute_fdr_prior_data.md)).

- path:

  Optional path to an `.rda` file containing FDR prior data to use, for
  an object whose `@fdr.prior.data` is empty. Omit to use
  `@fdr.prior.data`.

- mode:

  `"legacy"` (the default) or `"new"`; see Details. The SCAN2 pipeline
  uses `"new"` unless the configuration sets `mimic_legacy`.

- quiet:

  If `TRUE`, print no progress messages.

## Value

`object` with columns `nt`, `na`, `lysis.fdr` and `mda.fdr` added to
`@gatk` (by reference) and `@fdr` set to a list with the number of sites
per mutation type (`snv`, `indel`) and `mode`. An error if a required
slot is empty, or if `path` is given but `@fdr.prior.data` is already
filled.

## Details

First, the priors `nt` and `na` (relative numbers of true mutations and
artifacts) are looked up for every site by depth and allele fraction
from `@fdr.prior.data`, using
[`estimate_fdr_priors()`](https://jluquette.github.io/r-scan2/reference/estimate_fdr_priors.md).
Germline training sites get leave-one-out priors that exclude the site
itself.

The FDRs are then, with `mode`:

- `"new"`: at every site,
  `lysis.fdr = lysis.pv*na / (lysis.pv*na + lysis.beta*nt)`, and
  `mda.fdr` likewise from `mda.pv` and `mda.beta`.

- `"legacy"`: the original SCAN2 method,
  [`compute_fdr_legacy()`](https://jluquette.github.io/r-scan2/reference/compute_fdr_legacy.md),
  which takes the minimum FDR over p-value cutoffs. It is slow, so it is
  only computed for resampled training sites and sites close to the
  original candidate definition; other sites get `NA`.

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
x <- example_scan2()
# data.table::copy() keeps the example object unchanged
y <- compute_fdr(data.table::copy(x), mode="new", quiet=TRUE)
y@gatk[pass == TRUE | resampled.training.site == TRUE][1:5,
    .(chr, pos, muttype, nt, na, lysis.fdr, mda.fdr)]
#>       chr      pos muttype        nt        na    lysis.fdr      mda.fdr
#>    <char>    <int>  <char>     <num>     <num>        <num>        <num>
#> 1:     22 30008461     snv 0.1000000 0.9000000 5.452260e-02 3.120103e-06
#> 2:     22 30015375   indel 0.3333333 0.6666667 7.190987e-02 9.918144e-05
#> 3:     22 30015574   indel 0.1500000 0.8500000 2.066091e-02 6.401637e-08
#> 4:     22 30016513   indel 0.1000000 0.9000000 7.567356e-05 6.179186e-12
#> 5:     22 30047891     snv 0.2222222 0.7777778 7.567507e-01 3.839366e-01
```
