# Count allele frequencies in equal-width bins

Counts VAFs in `bins` equal-width bins over `[0, 1]`. Bins are closed on
the right, `(0, 1/bins]`, `(1/bins, 2/bins]` and so on, and a VAF of 0
goes in the first bin. Used by
[`fcontrol()`](https://jluquette.github.io/r-scan2/reference/fcontrol.md).

## Usage

``` r
bin_afs(afs, bins = 20)
```

## Arguments

- afs:

  Numeric vector of VAFs in `[0, 1]`.

- bins:

  Number of bins.

## Value

An integer vector of `bins` counts, named by the bin midpoints.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other mutation models and fdr:
[`compute_fdr_legacy()`](https://jluquette.github.io/r-scan2/reference/compute_fdr_legacy.md),
[`compute_fdr_prior_data_for_candidates()`](https://jluquette.github.io/r-scan2/reference/compute_fdr_prior_data_for_candidates.md),
[`compute_pvs_and_betas()`](https://jluquette.github.io/r-scan2/reference/compute_pvs_and_betas.md),
[`dreads()`](https://jluquette.github.io/r-scan2/reference/dreads.md),
[`estimate_fdr_priors()`](https://jluquette.github.io/r-scan2/reference/estimate_fdr_priors.md),
[`estimate_somatic_burden()`](https://jluquette.github.io/r-scan2/reference/estimate_somatic_burden.md),
[`fcontrol()`](https://jluquette.github.io/r-scan2/reference/fcontrol.md),
[`make_nt_tab()`](https://jluquette.github.io/r-scan2/reference/make_nt_tab.md),
[`min_fdr()`](https://jluquette.github.io/r-scan2/reference/min_fdr.md),
[`mut_model_tables()`](https://jluquette.github.io/r-scan2/reference/mut_model_tables.md)

## Examples

``` r
bin_afs(c(0, 0.04, 0.05, 0.5, 0.51, 1), bins=4)
#> 0.125 0.375 0.625 0.875 
#>     3     1     1     1 
```
