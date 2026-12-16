# Model p-values and power at each site

For each site, tests its alt read count against the mutation and
artifact models of
[`mut_model_tables()`](https://jluquette.github.io/r-scan2/reference/mut_model_tables.md).
Used by
[`compute_models()`](https://jluquette.github.io/r-scan2/reference/compute_models.md).

## Usage

``` r
compute_pvs_and_betas(
  altreads,
  dp,
  gp.mu,
  gp.sd,
  verbose = TRUE,
  n.threads = getOption("scan2.threads", 1L)
)
```

## Arguments

- altreads, dp:

  Alt read count and depth at each site.

- gp.mu, gp.sd:

  Allele balance estimate at each site (see
  [`infer_gp1()`](https://jluquette.github.io/r-scan2/reference/infer_gp1.md)),
  with `gp.mu` matched to the site's VAF (negative if the VAF is below
  0.5).

- verbose:

  If `TRUE`, show a progress bar (only for sites computed in R: those
  with missing or out-of-range values).

- n.threads:

  Number of threads (default: option `scan2.threads`, else 1). Results
  do not depend on it.

## Value

A data.frame with one row per site and columns `abc.pv`, `lysis.pv`,
`lysis.beta`, `mda.pv` and `mda.beta`.

## Details

The models are not unimodal, so "as or more extreme" means "as or less
probable". For each artifact model, the p-value (alpha, the chance of
calling an artifact) is the total probability, under the artifact model,
of read counts no more probable than the one observed; beta (the power,
the chance of calling a true mutation) is the probability of the same
read counts under the mutation model. Together with the expected numbers
of artifacts `N_A` and true mutations `N_T`, these give the false
discovery rate `alpha N_A / (alpha N_A + beta N_T)`.

`abc.pv` is the same p-value under the mutation model: a small value
means the read count is inconsistent with the local allele balance (the
allele balance consistency test). Computing the model tables is the most
expensive part of genotyping.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other mutation models and fdr:
[`bin_afs()`](https://jluquette.github.io/r-scan2/reference/bin_afs.md),
[`compute_fdr_legacy()`](https://jluquette.github.io/r-scan2/reference/compute_fdr_legacy.md),
[`compute_fdr_prior_data_for_candidates()`](https://jluquette.github.io/r-scan2/reference/compute_fdr_prior_data_for_candidates.md),
[`dreads()`](https://jluquette.github.io/r-scan2/reference/dreads.md),
[`estimate_fdr_priors()`](https://jluquette.github.io/r-scan2/reference/estimate_fdr_priors.md),
[`estimate_somatic_burden()`](https://jluquette.github.io/r-scan2/reference/estimate_somatic_burden.md),
[`fcontrol()`](https://jluquette.github.io/r-scan2/reference/fcontrol.md),
[`make_nt_tab()`](https://jluquette.github.io/r-scan2/reference/make_nt_tab.md),
[`min_fdr()`](https://jluquette.github.io/r-scan2/reference/min_fdr.md),
[`mut_model_tables()`](https://jluquette.github.io/r-scan2/reference/mut_model_tables.md)

## Examples

``` r
compute_pvs_and_betas(altreads=c(5, 1, 3), dp=c(10, 20, 12),
    gp.mu=c(0, 0.5, -1), gp.sd=c(0.5, 0.5, 1), verbose=FALSE)
#>         abc.pv   lysis.pv lysis.beta    mda.pv  mda.beta
#> 1 1.0000000000 0.09605759  0.5968727 0.0062831 0.5968727
#> 2 0.0001428503 0.15936246  0.8836613 0.7616187 0.9994281
#> 3 0.6979161569 0.67297614  0.6979162 0.2202057 0.6019988
```
