# Look up FDR priors for sites

Returns the expected numbers of true mutations (`nt`) and artifacts
(`na`) for each site, from the tables made by
[`compute_fdr_prior_data_for_candidates()`](https://jluquette.github.io/r-scan2/reference/compute_fdr_prior_data_for_candidates.md),
according to the site's VAF bin and depth class. Used by
[`compute_fdr()`](https://jluquette.github.io/r-scan2/reference/compute_fdr.md).

## Usage

``` r
estimate_fdr_priors(dp, af, prior.data, use.ghet.loo = FALSE)
```

## Arguments

- dp, af:

  Depth and VAF of each site.

- prior.data:

  FDR prior data for one mutation type, as in
  `object@fdr.prior.data$snv`.

- use.ghet.loo:

  If `TRUE`, use the leave-one-out tables, for germline het SNPs scored
  as if they were candidates.

## Value

A list with numeric vectors `nt` and `na`, one value per site.

## Details

Sites with depth 0 or VAF 0 go in the first VAF bin, and depths above
`max.dp` in the last depth class.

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
[`estimate_somatic_burden()`](https://jluquette.github.io/r-scan2/reference/estimate_somatic_burden.md),
[`fcontrol()`](https://jluquette.github.io/r-scan2/reference/fcontrol.md),
[`make_nt_tab()`](https://jluquette.github.io/r-scan2/reference/make_nt_tab.md),
[`min_fdr()`](https://jluquette.github.io/r-scan2/reference/min_fdr.md),
[`mut_model_tables()`](https://jluquette.github.io/r-scan2/reference/mut_model_tables.md)

## Examples

``` r
x <- example_scan2()
estimate_fdr_priors(dp=c(0, 10, 40), af=c(0, 0.2, 0.5),
    prior.data=x@fdr.prior.data$snv)
#> $nt
#> [1] 0.1 0.1 0.1
#> 
#> $na
#> [1] 0.1 1.9 0.1
#> 
```
