# Correlation of read-count VAFs after binomial sampling

A rough simulation of how sampling reads lowers the correlation between
the VAFs of two SNPs: correlated pairs of latent normal values are
transformed to allele balances in `[0, 1]`, reads are drawn binomially
at the given depth, and the correlation of the observed VAFs is
returned.
[`approx_abmodel_covariance()`](https://jluquette.github.io/r-scan2/reference/approx_abmodel_covariance.md)
inverts it to estimate the latent correlation from observed VAFs. For
diagnostics only: it is not an accurate model of real data.

## Usage

``` r
binomial_effect_on_correlation(cor, depth, n.samples = 10000)
```

## Arguments

- cor:

  Correlation of the latent normal values.

- depth:

  Read depth at both SNPs.

- n.samples:

  Number of simulated SNP pairs.

## Value

The correlation of the simulated VAFs, a single number.

## Details

The result is random; `n.samples=1e4` is still a little noisy,
especially at low depth.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other allele balance model: estimates at candidate sites:
[`adjust_phase()`](https://jluquette.github.io/r-scan2/reference/adjust_phase.md),
[`approx_abmodel_covariance()`](https://jluquette.github.io/r-scan2/reference/approx_abmodel_covariance.md),
[`compute_ab_given_sites_and_training_data()`](https://jluquette.github.io/r-scan2/reference/compute_ab_given_sites_and_training_data.md),
[`compute_nearest()`](https://jluquette.github.io/r-scan2/reference/compute_nearest.md),
[`find_nearest_germline()`](https://jluquette.github.io/r-scan2/reference/find_nearest_germline.md),
[`get_distance_distn()`](https://jluquette.github.io/r-scan2/reference/get_distance_distn.md),
[`get_training_sites_for_abmodel_by_range()`](https://jluquette.github.io/r-scan2/reference/get_training_sites_for_abmodel.md),
[`resample_germline()`](https://jluquette.github.io/r-scan2/reference/resample_germline.md)

## Examples

``` r
set.seed(1)
binomial_effect_on_correlation(0.8, depth=10)
#> [1] 0.5400138
binomial_effect_on_correlation(0.8, depth=100)
#> [1] 0.7525871
```
