# Expected true mutations and artifacts by VAF in one depth class

Estimates the population part of the FDR for candidates of one depth:
bounds on the number of true mutations among the candidates
([`estimate_somatic_burden()`](https://jluquette.github.io/r-scan2/reference/estimate_somatic_burden.md))
and, for each bound, the expected numbers of true mutations (`nt`) and
artifacts (`na`) in each VAF bin. Used by
[`compute_fdr_prior_data_for_candidates()`](https://jluquette.github.io/r-scan2/reference/compute_fdr_prior_data_for_candidates.md).

## Usage

``` r
fcontrol(
  germ.df,
  som.df,
  bins = 20,
  rough.interval = 0.99,
  eps = 0.1,
  quiet = FALSE
)
```

## Arguments

- germ.df, som.df:

  Data.frames of germline het SNPs and somatic candidates with columns
  `af` and `dp`. Germline VAFs of 0 and `NA` VAFs are dropped.

- bins:

  Number of VAF bins.

- rough.interval:

  Passed to
  [`estimate_somatic_burden()`](https://jluquette.github.io/r-scan2/reference/estimate_somatic_burden.md).

- eps:

  Minimum of `nt` and `na`.

- quiet:

  If `FALSE`, print the depth and the bounds.

## Value

A list with `est.somatic.burden` (`min` and `max`), `binmids` (VAF bin
midpoints), `g` and `s` (germline and candidate counts per bin) and
`pops`: a list with elements `min` and `max`, each a matrix with columns
`nt` and `na` and one row per bin. If there are no germline SNPs, the
burden is `c(0, 0)` and `pops` is `NULL`.

## Details

True mutations are spread over the VAF bins like the germline het SNPs;
artifacts are the remaining candidates. Both are at least `eps`, so that
the FDR is never exactly 0; the value is arbitrary.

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
[`make_nt_tab()`](https://jluquette.github.io/r-scan2/reference/make_nt_tab.md),
[`min_fdr()`](https://jluquette.github.io/r-scan2/reference/min_fdr.md),
[`mut_model_tables()`](https://jluquette.github.io/r-scan2/reference/mut_model_tables.md)

## Examples

``` r
set.seed(1)
germ <- data.frame(dp=20, af=rbinom(2000, 20, 0.5) / 20)
som <- data.frame(dp=20, af=c(rbinom(100, 20, 0.5), rbinom(400, 20, 0.1)) / 20)
fc <- fcontrol(germ, som, bins=10)
#> fcontrol: dp=20, max.s=500 (500), n.subpops=100, min=4, max=96
fc$est.somatic.burden
#> min max 
#>   4  96 
fc$pops$max
#>          nt      na
#> 0.05  0.100 270.900
#> 0.15  0.576 110.424
#> 0.25  4.944  21.056
#> 0.35 19.248   2.752
#> 0.45 32.736   0.100
#> 0.55 25.488   3.512
#> 0.65 11.136   0.100
#> 0.75  1.728   0.100
#> 0.85  0.144   0.100
#> 0.95  0.100   0.100
```
