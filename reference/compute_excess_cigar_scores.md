# Score sites for excess CIGAR operations

A step of the SCAN2 pipeline, after
[`add_cigar_data()`](https://jluquette.github.io/r-scan2/reference/add_cigar_data.md):
scores every site for excess indel and clipping CIGAR operations in the
single cell (see
[`cigar_emp_score()`](https://jluquette.github.io/r-scan2/reference/cigar_emp_score.md))
and records the score cutoffs that the CIGAR filters in
[`call_mutations()`](https://jluquette.github.io/r-scan2/reference/call_mutations.md)
use.

## Usage

``` r
compute_excess_cigar_scores(
  object,
  null.path = NULL,
  precomputed.path = NULL,
  legacy = TRUE,
  quiet = FALSE
)

# S4 method for class 'SCAN2'
compute_excess_cigar_scores(
  object,
  null.path = NULL,
  precomputed.path = NULL,
  legacy = TRUE,
  quiet = FALSE
)
```

## Arguments

- object:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object on which
  [`add_cigar_data()`](https://jluquette.github.io/r-scan2/reference/add_cigar_data.md)
  has been run.

- null.path:

  Path to a table of null sites with precomputed scores, or `NULL` to
  use the object's own training sites (see
  [`cigar_get_null_sites()`](https://jluquette.github.io/r-scan2/reference/cigar_get_null_sites.md)).

- precomputed.path:

  Path to a bgzipped, tabix-indexed table of precomputed `id.score` and
  `hs.score` for the object's sites, or `NULL` to compute them.

- legacy:

  If `TRUE`, match the original SCAN2 (see
  [`cigar_emp_score()`](https://jluquette.github.io/r-scan2/reference/cigar_emp_score.md)
  and
  [`cigar_get_null_sites()`](https://jluquette.github.io/r-scan2/reference/cigar_get_null_sites.md)).

- quiet:

  If `FALSE`, report progress and timings.

## Value

`object` with columns `id.score` and `hs.score` added to its `gatk`
table (by reference), and its `excess.cigar.scores` slot set to a list
with elements `snv` and `indel`, each a one-row data.frame of `sites`,
`null.sites`, the cutoffs `id.score.q` and `hs.score.q`, and `legacy`.
Stops if a precomputed table does not match the object's sites.

## Details

For each mutation type the cutoffs are the `cg.id.q` and `cg.hs.q`
quantiles (from the configuration's `*_cigar_id_score_quantile_cutoff`
and `*_cigar_hs_score_quantile_cutoff`, 0.05 in the tiny example) of the
null sites' own scores. A site passes a CIGAR filter if its score is at
least the cutoff (greater than, in legacy mode). The null sites' scores
are those stored in `null.path`, which the pipeline computes once for
the whole genome. With `null.path=NULL`, they are the `id.score` and
`hs.score` columns already in the object's table, so the cutoffs are
`NA` if the scores have not been computed before.

Scoring is slow, so scores computed earlier can be read from
`precomputed.path` instead; that table must list exactly the object's
sites, in the same order.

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
x <- example_scan2()
null.path <- system.file("extdata", "legacy_tiny_cigardata.tab.gz", package="scan2")
x <- compute_excess_cigar_scores(x, null.path=null.path, quiet=TRUE)
x@excess.cigar.scores
#> $snv
#>    sites null.sites id.score.q hs.score.q legacy
#> 5%  1855         41 0.04878049 0.04878049   TRUE
#> 
#> $indel
#>    sites null.sites id.score.q hs.score.q legacy
#> 5%   595          4     0.2875       0.25   TRUE
#> 
```
