# Tables of expected true mutations and artifacts

`make_nt_tab()` returns the expected number of true mutations (`N_T`) in
each VAF bin and depth class: the class's burden (`b.vec`) spread over
VAF bins in proportion to the germline het SNPs. `make_na_tab()` returns
the expected number of artifacts (`N_A`): the candidates in each bin
minus `N_T`. Used by
[`compute_fdr_prior_data_for_candidates()`](https://jluquette.github.io/r-scan2/reference/compute_fdr_prior_data_for_candidates.md).

## Usage

``` r
make_nt_tab(prior.data)

make_na_tab(prior.data)
```

## Arguments

- prior.data:

  A list with `bins`, `eps`, `b.vec` (burden per depth class), `g.tab`
  and `s.tab` (germline and candidate counts, VAF bins by depth class),
  as returned by
  [`compute_fdr_prior_data_for_candidates()`](https://jluquette.github.io/r-scan2/reference/compute_fdr_prior_data_for_candidates.md).

## Value

A matrix with one row per VAF bin and one column per depth class.

## Details

All values are at least `eps`. A depth class with no candidates or no
germline SNPs gets `eps` in every bin.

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
[`min_fdr()`](https://jluquette.github.io/r-scan2/reference/min_fdr.md),
[`mut_model_tables()`](https://jluquette.github.io/r-scan2/reference/mut_model_tables.md)

## Examples

``` r
x <- example_scan2()
pd <- x@fdr.prior.data$snv
nt <- make_nt_tab(pd)
na <- make_na_tab(pd)
nt[, 11:13]
#>            [,1] [,2] [,3]
#>  [1,] 0.1000000  0.1  0.1
#>  [2,] 0.1000000  0.1  0.1
#>  [3,] 0.1000000  0.1  0.1
#>  [4,] 0.1000000  0.1  0.1
#>  [5,] 0.1000000  0.1  0.1
#>  [6,] 0.1818182  0.1  0.1
#>  [7,] 0.1000000  0.1  0.1
#>  [8,] 0.2727273  0.1  0.1
#>  [9,] 0.1000000  0.1  0.1
#> [10,] 0.1000000  0.1  0.1
#> [11,] 0.1000000  0.1  0.1
#> [12,] 0.1818182  0.1  0.1
#> [13,] 0.1000000  0.1  0.1
#> [14,] 0.1000000  0.1  0.1
#> [15,] 0.1000000  0.1  0.1
#> [16,] 0.1000000  0.1  0.1
#> [17,] 0.1000000  0.1  0.1
#> [18,] 0.1000000  0.1  0.1
#> [19,] 0.1000000  0.1  0.1
#> [20,] 0.1818182  0.1  0.1
na[, 11:13]
#>       [,1] [,2] [,3]
#>  [1,]  0.1  0.1  0.1
#>  [2,]  0.1  0.1  0.1
#>  [3,]  0.1  0.1  0.1
#>  [4,]  1.9  3.9  1.9
#>  [5,]  0.1  0.1  0.1
#>  [6,]  0.1  0.1  0.1
#>  [7,]  0.1  0.1  0.1
#>  [8,]  0.1  0.1  0.1
#>  [9,]  0.1  0.1  0.1
#> [10,]  0.1  0.1  0.1
#> [11,]  0.1  0.1  0.1
#> [12,]  0.1  0.1  0.1
#> [13,]  0.1  0.1  0.1
#> [14,]  0.1  0.1  0.1
#> [15,]  0.1  0.1  0.1
#> [16,]  0.1  0.1  0.1
#> [17,]  0.1  0.1  0.1
#> [18,]  0.1  0.1  0.1
#> [19,]  0.1  0.1  0.1
#> [20,]  0.1  0.1  0.1
```
