# Bounds on the number of true mutations among candidates

A heuristic estimate of how many of the somatic candidates in a depth
class can be true mutations, from their VAF distribution. True mutations
should have VAFs distributed like germline het SNPs, so a number of true
mutations `N` is plausible if `N` VAFs drawn from the germline
distribution usually fit under the candidates' VAF histogram in every
bin. Used by
[`fcontrol()`](https://jluquette.github.io/r-scan2/reference/fcontrol.md).

## Usage

``` r
estimate_somatic_burden(
  fc,
  max.s = 5000,
  n.subpops = 10,
  rough.interval = 0.99
)
```

## Arguments

- fc:

  A list with `g`, germline VAF bin counts, and `s`, candidate VAF bin
  counts (see
  [`bin_afs()`](https://jluquette.github.io/r-scan2/reference/bin_afs.md)).

- max.s:

  Largest number of true mutations considered (exclusive).

- n.subpops:

  Number of values above 100 tried.

- rough.interval:

  Width of the rough interval.

## Value

A named numeric vector: `min` and `max` numbers of true mutations. 0 if
no number fits (e.g. the germline and candidate VAFs do not overlap).

## Details

For each `N` from 1 to 100, and `n.subpops` values from 101 to `max.s`,
1000 multinomial draws are simulated and the fraction that fit is
recorded. The minimum is the largest `N` that fits in at least
`1 - (1 - rough.interval)/2` of draws, and the maximum the largest that
fits in at least `(1 - rough.interval)/2`. This is not a confidence
interval. The result is random: set a seed for reproducible results.

This is the burden among candidates (the callable burden), not a
genome-wide estimate; see
[`compute_mutburden()`](https://jluquette.github.io/r-scan2/reference/compute_mutburden.md)
for that.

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
[`fcontrol()`](https://jluquette.github.io/r-scan2/reference/fcontrol.md),
[`make_nt_tab()`](https://jluquette.github.io/r-scan2/reference/make_nt_tab.md),
[`min_fdr()`](https://jluquette.github.io/r-scan2/reference/min_fdr.md),
[`mut_model_tables()`](https://jluquette.github.io/r-scan2/reference/mut_model_tables.md)

## Examples

``` r
set.seed(1)
g <- c(1, 5, 20, 40, 20, 5, 1) * 10   # germline VAFs: centered on 0.5
s <- c(30, 20, 10, 8, 4, 1, 0)       # candidates: mostly low VAF artifacts
estimate_somatic_burden(list(g=g, s=s), max.s=sum(s), n.subpops=10)
#> min max 
#>   0  24 
```
