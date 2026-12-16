# Probability of the number of alt reads given an allele balance estimate

The probability of seeing `ys` alt reads out of `d` at a site whose
allele balance is uncertain: the reads are binomial with probability
`1/(factor*(1 + exp(-b)))`, and the logit allele balance `b` is normal
with mean `gp.mu` and standard deviation `gp.sd` (from
[`infer_gp1()`](https://jluquette.github.io/r-scan2/reference/infer_gp1.md)).
[`mut_model_tables()`](https://jluquette.github.io/r-scan2/reference/mut_model_tables.md)
uses it for the mutation and artifact models.

## Usage

``` r
dreads(ys, d, gp.mu, gp.sd, factor = 1)
```

## Arguments

- ys:

  Numbers of alt reads.

- d:

  Depth.

- gp.mu, gp.sd:

  Mean and standard deviation of the logit allele balance.

- factor:

  Divides the VAF: 1 for a mutation on one haplotype, 2 or 4 for the
  artifact models.

## Value

A numeric vector of probabilities, one per element of `ys`.

## Details

The integral over `b` has no closed form; it is computed by
Gauss-Hermite quadrature with 128 nodes
([`fastGHQuad::ghQuad()`](https://rdrr.io/pkg/fastGHQuad/man/ghQuad.html)).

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
[`estimate_fdr_priors()`](https://jluquette.github.io/r-scan2/reference/estimate_fdr_priors.md),
[`estimate_somatic_burden()`](https://jluquette.github.io/r-scan2/reference/estimate_somatic_burden.md),
[`fcontrol()`](https://jluquette.github.io/r-scan2/reference/fcontrol.md),
[`make_nt_tab()`](https://jluquette.github.io/r-scan2/reference/make_nt_tab.md),
[`min_fdr()`](https://jluquette.github.io/r-scan2/reference/min_fdr.md),
[`mut_model_tables()`](https://jluquette.github.io/r-scan2/reference/mut_model_tables.md)

## Examples

``` r
p <- dreads(0:10, d=10, gp.mu=0, gp.sd=0.5)
round(p, 3)
#>  [1] 0.006 0.027 0.070 0.126 0.175 0.194 0.175 0.126 0.070 0.027 0.006
sum(p)
#> [1] 1
```
