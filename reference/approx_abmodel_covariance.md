# Empirical correlation of allele balance between neighboring SNPs

A model-free check of the allele balance model: the correlation between
the phased VAFs of adjacent training SNPs, by the distance between them.
Used by the allele balance model diagnostics, which compare it with the
fitted covariance
([`K_func()`](https://jluquette.github.io/r-scan2/reference/K_func.md)).

## Usage

``` r
approx_abmodel_covariance(object, bin.breaks = 10^(0:5))
```

## Arguments

- object:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object with its `gatk` table.

- bin.breaks:

  Distance breaks of the bins, in base pairs.

## Value

A
[data.table::data.table](https://rdrr.io/pkg/data.table/man/data.table.html)
with one row per chromosome and bin: `bin`, `chr`, `n.pairs`,
`n.complete.pairs`, `bin.min`, `bin.max`, `mean.dist`, `max.dist`,
`observed.cor`, `mean.dp` and `corrected.cor`.

## Details

Pairs of adjacent training SNPs are binned by distance. In each bin the
observed VAF correlation is computed (`NA` with fewer than 3 complete
pairs, and limited to `[-0.99, 0.99]`). Read sampling lowers observed
correlations, so `corrected.cor` estimates the latent correlation by
inverting
[`binomial_effect_on_correlation()`](https://jluquette.github.io/r-scan2/reference/binomial_effect_on_correlation.md)
at the bin's mean depth of the first SNP of each pair. The correction is
simulated, so results vary slightly between runs; it is slow-ish (a few
seconds) because each distinct depth is simulated. Very narrow bins with
few pairs can make it fail.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other allele balance model: estimates at candidate sites:
[`adjust_phase()`](https://jluquette.github.io/r-scan2/reference/adjust_phase.md),
[`binomial_effect_on_correlation()`](https://jluquette.github.io/r-scan2/reference/binomial_effect_on_correlation.md),
[`compute_ab_given_sites_and_training_data()`](https://jluquette.github.io/r-scan2/reference/compute_ab_given_sites_and_training_data.md),
[`compute_nearest()`](https://jluquette.github.io/r-scan2/reference/compute_nearest.md),
[`find_nearest_germline()`](https://jluquette.github.io/r-scan2/reference/find_nearest_germline.md),
[`get_distance_distn()`](https://jluquette.github.io/r-scan2/reference/get_distance_distn.md),
[`get_training_sites_for_abmodel_by_range()`](https://jluquette.github.io/r-scan2/reference/get_training_sites_for_abmodel.md),
[`resample_germline()`](https://jluquette.github.io/r-scan2/reference/resample_germline.md)

## Examples

``` r
x <- example_scan2()
set.seed(1)
cors <- approx_abmodel_covariance(x)
print(cors)
#>              bin    chr n.pairs n.complete.pairs bin.min bin.max   mean.dist
#>            <ord> <char>   <int>            <int>   <num>   <num>       <num>
#> 1:        (1,10]     22       8                8       1   1e+01     4.37500
#> 2:      (10,100]     22      54               51      10   1e+02    55.42593
#> 3:   (100,1e+03]     22     328              306     100   1e+03   478.58841
#> 4: (1e+03,1e+04]     22     355              343    1000   1e+04  2555.53521
#> 5: (1e+04,1e+05]     22      27               25   10000   1e+05 25071.51852
#>    max.dist observed.cor mean.dp corrected.cor
#>       <int>        <num>   <int>         <num>
#> 1:        9    0.9900000      24     0.9900000
#> 2:       96    0.9783311      32     0.9900000
#> 3:      993    0.8901119      35     0.9900000
#> 4:     9781    0.8082322      37     0.9128014
#> 5:    96639    0.1725589      31     0.1959100
```
