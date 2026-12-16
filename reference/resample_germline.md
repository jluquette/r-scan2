# Resample germline SNPs to match somatic candidates' spacing

Chooses a subset of germline het SNPs whose distances to the nearest
other SNP are distributed like the distances from somatic candidates to
their nearest SNP. Sensitivity estimated on this subset is not inflated
by germline SNPs being closer to other SNPs (and so having better allele
balance estimates) than candidates. Used by
[`gatk_resample_training_sites()`](https://jluquette.github.io/r-scan2/reference/gatk_resample_training_sites.md).

## Usage

``` r
resample_germline(sites, hsnps, M = 50, seed = 0)
```

## Arguments

- sites:

  A data.frame of somatic candidates with columns `chr` and `pos`.

- hsnps:

  A data.frame of germline het SNPs with columns `chr` and `pos`, sorted
  by chromosome and position.

- M:

  Rejection sampling constant.

- seed:

  Random seed.

## Value

A list with `selection`, a data.frame with one row per SNP (in the order
of `hsnps`) and columns `dist` (distance to the nearest SNP), `ds`,
`dh`, `u` (the uniform random number) and `keep` (logical); and `dist.s`
and `dist.h`, the two distance histograms. If either input has no rows,
`selection` has no rows and the histograms are `NULL`.

## Details

Distances are compared on a log10 scale with
[`get_distance_distn()`](https://jluquette.github.io/r-scan2/reference/get_distance_distn.md)
(10 bp to 100 kb). Each SNP is kept with probability `ds / (M * dh)`
(rejection sampling), where `ds` and `dh` are the probabilities of its
distance bin among candidates and among SNPs. Larger `M` keeps fewer
SNPs; the result matches the candidates' distribution well only if
`ds / dh` is at most `M`. Somatic candidates are used rather than random
positions because they share the alignability of real sites.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other allele balance model: estimates at candidate sites:
[`adjust_phase()`](https://jluquette.github.io/r-scan2/reference/adjust_phase.md),
[`approx_abmodel_covariance()`](https://jluquette.github.io/r-scan2/reference/approx_abmodel_covariance.md),
[`binomial_effect_on_correlation()`](https://jluquette.github.io/r-scan2/reference/binomial_effect_on_correlation.md),
[`compute_ab_given_sites_and_training_data()`](https://jluquette.github.io/r-scan2/reference/compute_ab_given_sites_and_training_data.md),
[`compute_nearest()`](https://jluquette.github.io/r-scan2/reference/compute_nearest.md),
[`find_nearest_germline()`](https://jluquette.github.io/r-scan2/reference/find_nearest_germline.md),
[`get_distance_distn()`](https://jluquette.github.io/r-scan2/reference/get_distance_distn.md),
[`get_training_sites_for_abmodel_by_range()`](https://jluquette.github.io/r-scan2/reference/get_training_sites_for_abmodel.md)

## Examples

``` r
x <- example_scan2()
hsnps <- x@gatk[training.site == TRUE & muttype == "snv"]
cands <- x@gatk[somatic.candidate == TRUE & muttype == "snv"]
r <- resample_germline(cands, hsnps, M=20)
sum(r$selection$keep)
#> [1] 56
plot(r$dist.h$mids, r$dist.h$density, type="h", xlab="log10 distance",
    ylab="probability")
points(r$dist.s$mids, r$dist.s$density, col=2)
```
