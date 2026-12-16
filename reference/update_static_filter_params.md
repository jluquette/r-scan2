# Change static filter parameters and redo the later steps

Changes static filter parameters (such as the minimum single cell depth)
of an analyzed
[SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
object and recomputes everything that depends on them, in minutes rather
than rerunning SCAN2. Use it to explore the effect of a parameter;
[`vary_static_filter_param()`](https://jluquette.github.io/r-scan2/reference/vary_static_filter_param.md)
does this over a range of values.

## Usage

``` r
update_static_filter_params(
  object,
  fdr.prior.mode,
  fdr.mode,
  compute.static.filters.mode,
  new.params = list(snv = list(), indel = list()),
  quiet = 0
)

# S4 method for class 'SCAN2'
update_static_filter_params(
  object,
  fdr.prior.mode,
  fdr.mode,
  compute.static.filters.mode,
  new.params = list(snv = list(), indel = list()),
  quiet = 0
)
```

## Arguments

- object:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object.

- fdr.prior.mode, fdr.mode, compute.static.filters.mode:

  Mode (`"new"` or `"legacy"`) for that step; if missing, the mode
  recorded in the object.

- new.params:

  A list with elements `snv` and/or `indel`, each a named list of new
  values for existing static filter parameters, e.g.
  `list(snv=list(min.sc.dp=8), indel=list())`. Unknown parameter names
  are set anyway, with a warning.

- quiet:

  0: print all messages; 1: only this function's messages; 2: none.

## Value

The updated
[SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
object. An error if `new.params` has elements other than `snv` and
`indel`.

## Details

Filtering the final calls with stricter cutoffs is not equivalent:
SCAN2's FDR heuristic estimates the fraction of true mutations among the
candidate sites, so changing the candidates changes every FDR. This
function therefore re-annotates somatic candidates, recomputes the
static filters, and, for each step already run, redoes FDR priors
([`compute_fdr_prior_data()`](https://jluquette.github.io/r-scan2/reference/compute_fdr_prior_data.md)),
per-site FDR
([`compute_fdr()`](https://jluquette.github.io/r-scan2/reference/compute_fdr.md)),
calling
([`call_mutations()`](https://jluquette.github.io/r-scan2/reference/call_mutations.md),
at its default `target.fdr` of 0.01) and the mutation burden
([`compute_mutburden()`](https://jluquette.github.io/r-scan2/reference/compute_mutburden.md)).
Signature rescue calls (`rescue` set to `NA`) and spatial sensitivity
results are discarded, not recomputed. Each step uses the mode recorded
in the object unless overridden. To change only the target FDR, use
[`call_mutations()`](https://jluquette.github.io/r-scan2/reference/call_mutations.md)
instead, which is much faster.

The `gatk` table is modified by reference, so the original object
changes too; pass a copy (`data.table::copy(x)`) to keep it.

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
[`read_integrated_table()`](https://jluquette.github.io/r-scan2/reference/read_integrated_table.md)

## Examples

``` r
x <- example_scan2()
y <- update_static_filter_params(data.table::copy(x),
    new.params=list(snv=list(min.sc.dp=8), indel=list()), quiet=1)
#>     (snv) updating min.sc.dp: 6 -> 8
#>     voiding N_T/N_A FDR prior calculations
#>     voiding per-locus FDR calculations
#>     recalling all mutations
#>     recalling all mutations
#> Warning: only 56 resampled germline sites were detected; aborting genome-wide extrapolation. Typical whole-genome experiments include ~10-100,000 germline sites
#> Warning: only 48 resampled germline sites were detected; aborting genome-wide extrapolation. Typical whole-genome experiments include ~10-100,000 germline sites
#>     voiding spatial sensitivity estimates
y@static.filter.params$snv$min.sc.dp
#> [1] 8
x@static.filter.params$snv$min.sc.dp   # unchanged
#> [1] 6
```
