# Correct short-range phase switches between neighboring germline SNPs

An experimental heuristic, not used by the SCAN2 pipeline. Walking along
the heterozygous SNPs in order, it swaps the two haplotype counts of a
SNP whenever the swapped VAF is closer to the (possibly corrected) VAF
of the previous SNP within `dist.cutoff` bases. The aim is to stop the
allele balance from jumping between values near 0 and 1 in strongly
imbalanced regions.

## Usage

``` r
adjust_phase(pht, dist.cutoff = 10000, quiet = FALSE)
```

## Arguments

- pht:

  A
  [data.table::data.table](https://rdrr.io/pkg/data.table/man/data.table.html)
  of germline SNPs on one chromosome, sorted by position, with columns
  `pos`, `phased.hap1` and `phased.hap2` (read counts on each
  haplotype). Modified by reference.

- dist.cutoff:

  Only compare SNPs less than this many bases apart.

- quiet:

  If `FALSE`, print a warning that the method is experimental and the
  neighboring-SNP VAF correlation after adjustment. The correlation
  before adjustment is always printed.

## Value

Called for its side effect: `pht` gains a logical column
`phase.adjusted` and has `phased.hap1` and `phased.hap2` swapped where
it is `TRUE`. Returns `NULL` invisibly.

## Details

This is not accurate long-range phasing: in balanced regions (VAF near
0.5) small phase errors are likely, but they should not affect the
mutation models. Ties are not swapped, which biases the adjusted VAFs a
little. Sites with a missing VAF (depth 0) are never swapped and break
the chain for the next site.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other allele balance model: estimates at candidate sites:
[`approx_abmodel_covariance()`](https://jluquette.github.io/r-scan2/reference/approx_abmodel_covariance.md),
[`binomial_effect_on_correlation()`](https://jluquette.github.io/r-scan2/reference/binomial_effect_on_correlation.md),
[`compute_ab_given_sites_and_training_data()`](https://jluquette.github.io/r-scan2/reference/compute_ab_given_sites_and_training_data.md),
[`compute_nearest()`](https://jluquette.github.io/r-scan2/reference/compute_nearest.md),
[`find_nearest_germline()`](https://jluquette.github.io/r-scan2/reference/find_nearest_germline.md),
[`get_distance_distn()`](https://jluquette.github.io/r-scan2/reference/get_distance_distn.md),
[`get_training_sites_for_abmodel_by_range()`](https://jluquette.github.io/r-scan2/reference/get_training_sites_for_abmodel.md),
[`resample_germline()`](https://jluquette.github.io/r-scan2/reference/resample_germline.md)

## Examples

``` r
pht <- data.table::data.table(pos=c(100, 600, 900, 50000),
    phased.hap1=c(9, 1, 8, 2), phased.hap2=c(1, 9, 2, 8))
adjust_phase(pht)
#> WARNING: adjust_phase is EXPERIMENTAL!
#> adjust_phase: neighboring hSNP correlation before adjustment: -1.000
#> adjust_phase: neighboring hSNP correlation after adjustment: 0.991
pht   # the SNP at 600 is swapped; the one at 50000 is too far away
#>      pos phased.hap1 phased.hap2 phase.adjusted
#>    <num>       <num>       <num>         <lgcl>
#> 1:   100           9           1          FALSE
#> 2:   600           9           1           TRUE
#> 3:   900           8           2          FALSE
#> 4: 50000           2           8          FALSE
```
