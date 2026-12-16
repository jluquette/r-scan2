# Read count distributions under the mutation and artifact models

For a site with depth `dp`, returns the probability of each number of
alt reads (0 to `dp`) under the three SCAN2 models (see
[`dreads()`](https://jluquette.github.io/r-scan2/reference/dreads.md)).

## Usage

``` r
mut_model_tables(dp, gp.mu, gp.sd)
```

## Arguments

- dp:

  Depth at the site.

- gp.mu, gp.sd:

  Mean and standard deviation of the logit allele balance.

## Value

A data.frame with `dp + 1` rows and columns `dps` (number of alt reads),
`mut`, `pre` and `mda` (probabilities; each column sums to 1).

## Details

The models are:

- `mut`: a true mutation on the haplotype with allele balance
  `1/(1 + exp(-gp.mu))`, so its VAF follows the allele balance.

- `pre`: an amplification artifact arising early (the "lysis" or
  pre-amplification artifact), with VAF about half the allele balance of
  either haplotype.

- `mda`: an artifact arising during MDA amplification, with VAF about a
  quarter of the allele balance of either haplotype.

The artifact models average over the two haplotypes (`gp.mu` and
`-gp.mu`), so they are symmetric in the sign of `gp.mu`. The mutation
model is not: `gp.mu` should already be matched to the site's VAF (above
or below 0.5), as the pipeline does.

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
[`min_fdr()`](https://jluquette.github.io/r-scan2/reference/min_fdr.md)

## Examples

``` r
tb <- mut_model_tables(dp=10, gp.mu=0.3, gp.sd=0.5)
round(tb, 3)
#>    dps   mut   pre   mda
#> 1    0 0.002 0.079 0.281
#> 2    1 0.012 0.197 0.360
#> 3    2 0.037 0.256 0.230
#> 4    3 0.081 0.223 0.095
#> 5    4 0.135 0.143 0.028
#> 6    5 0.181 0.069 0.006
#> 7    6 0.197 0.025 0.001
#> 8    7 0.172 0.007 0.000
#> 9    8 0.115 0.001 0.000
#> 10   9 0.054 0.000 0.000
#> 11  10 0.013 0.000 0.000
matplot(tb$dps, tb[, -1], type="l", lty=1, xlab="alt reads", ylab="probability")
```
