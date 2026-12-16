# Lowest FDR at which a site would be called

Given a site's p-value and the (alpha, beta) of a series of calling
thresholds, returns the lowest FDR,
`alpha N_A / (alpha N_A + beta N_T)`, among the thresholds at which the
site would be called (alpha at least the p-value). Used by
[`compute_fdr_legacy()`](https://jluquette.github.io/r-scan2/reference/compute_fdr_legacy.md).

## Usage

``` r
min_fdr(pv, alphas, betas, nt, na)
```

## Arguments

- pv:

  The site's p-value.

- alphas, betas:

  Alpha and beta of each threshold.

- nt, na:

  Expected numbers of true mutations and artifacts (see
  [`estimate_fdr_priors()`](https://jluquette.github.io/r-scan2/reference/estimate_fdr_priors.md)).

## Value

The minimum FDR, a single number.

## Details

A threshold with alpha 1, beta 0 and FDR 1 is always included, so the
result is at most 1. A threshold with `alpha*na + beta*nt` of 0 has FDR
0.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other mutation models and fdr:
[`bin_afs()`](https://jluquette.github.io/r-scan2/reference/bin_afs.md),
[`compute_fdr_legacy()`](https://jluquette.github.io/r-scan2/reference/compute_fdr_legacy.md),
[`compute_fdr_prior_data_for_candidates()`](https://jluquette.github.io/r-scan2/reference/compute_fdr_prior_data_for_candidates.md),
[`compute_pvs_and_betas()`](https://jluquette.github.io/r-scan2/reference/compute_pvs_and_betas.md),
[`dreads()`](https://jluquette.github.io/r-scan2/reference/dreads.md),
[`estimate_fdr_priors()`](https://jluquette.github.io/r-scan2/reference/estimate_fdr_priors.md),
[`estimate_somatic_burden()`](https://jluquette.github.io/r-scan2/reference/estimate_somatic_burden.md),
[`fcontrol()`](https://jluquette.github.io/r-scan2/reference/fcontrol.md),
[`make_nt_tab()`](https://jluquette.github.io/r-scan2/reference/make_nt_tab.md),
[`mut_model_tables()`](https://jluquette.github.io/r-scan2/reference/mut_model_tables.md)

## Examples

``` r
min_fdr(pv=0.01, alphas=c(0.001, 0.01, 0.1), betas=c(0.2, 0.5, 0.9), nt=5, na=50)
#> [1] 0.1666667
```
