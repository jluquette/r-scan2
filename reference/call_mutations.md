# Call somatic mutations

Passes somatic mutations: candidate sites that pass all static filters
and whose FDRs under both artifact models are at most `target.fdr`. Also
marks which germline training sites would pass the same tests, for
estimating sensitivity.

## Usage

``` r
call_mutations(object, target.fdr = 0.01, quiet = FALSE)

# S4 method for class 'SCAN2'
call_mutations(object, target.fdr = 0.01, quiet = FALSE)
```

## Arguments

- object:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object with FDRs computed
  ([`compute_fdr()`](https://jluquette.github.io/r-scan2/reference/compute_fdr.md))
  and CIGAR score cutoffs.

- target.fdr:

  Maximum FDR for a call, for both artifact models.

- quiet:

  Currently unused.

## Value

`object` with the columns added to `@gatk` (by reference) and
`@call.mutations` set to a list: the numbers of passing SNVs and indels
(`snv.pass`, `indel.pass`) and of passing resampled training sites
(`snv.resampled.training.pass`, `indel.resampled.training.pass`),
`target.fdr`, `suppress.shared.indels` and `suppress.all.indels`. An
error if a required slot is empty.

## Details

Columns added to `@gatk`:

- `pass`: `somatic.candidate`, `static.filter`,
  `lysis.fdr <= target.fdr` and `mda.fdr <= target.fdr`. Indels are also
  subject to the cross-sample checks below.

- `training.pass` (training sites only): the CIGAR, depth, allele
  balance consistency and minimum alt read tests, and both FDRs at most
  `target.fdr`. Bulk, dbSNP, low mapping quality, panel and MDA indel
  artifact tests are left out because germline sites fail them by
  nature.

- `rescue.candidate`, `rweight`, `rescue.fdr`, `rescue`: reset to
  `FALSE`/`NA`, undoing any earlier signature-based rescue
  ([`mutsig_rescue()`](https://jluquette.github.io/r-scan2/reference/mutsig_rescue.md)).

Indel calling relies on the cross-sample panel to remove germline and
recurrent artifacts, which needs cells from more than one individual. If
the panel has only one individual, indels seen in more than one cell are
not passed (`suppress.shared.indels`). If it has only one cell (the
maximum `unique.cells` is at most 2, because bulks are counted), no
indels are passed (`suppress.all.indels`).

Calls depend on the candidate set, which the static filter parameters
define. After changing them, rerun the steps from
[`compute_static_filters()`](https://jluquette.github.io/r-scan2/reference/compute_static_filters.md)
on, or use
[`update_static_filter_params()`](https://jluquette.github.io/r-scan2/reference/update_static_filter_params.md).
Must be run on a whole object, not a chunk.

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
x <- example_scan2()
# data.table::copy() keeps the example object unchanged
y <- call_mutations(data.table::copy(x), target.fdr=0.1)
str(y@call.mutations)
#> List of 7
#>  $ snv.pass                     : int 0
#>  $ snv.resampled.training.pass  : int 10
#>  $ indel.pass                   : int 0
#>  $ indel.resampled.training.pass: int 0
#>  $ target.fdr                   : num 0.1
#>  $ suppress.shared.indels       : logi TRUE
#>  $ suppress.all.indels          : logi FALSE
```
