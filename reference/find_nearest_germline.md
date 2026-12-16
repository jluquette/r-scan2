# Position of the nearest germline site to each somatic site

For each site in `som`, finds the closest site in `germ` on the same
chromosome. Used by
[`resample_germline()`](https://jluquette.github.io/r-scan2/reference/resample_germline.md)
to measure how far somatic candidates are from germline heterozygous
SNPs.

## Usage

``` r
find_nearest_germline(som, germ, chrs)
```

## Arguments

- som:

  A data.frame of somatic sites with columns `chr` and `pos`.

- germ:

  A data.frame of germline sites with columns `chr` and `pos`, sorted by
  position.

- chrs:

  Chromosomes to process; sites on other chromosomes get `NA`.

## Value

`som` with a column `nearest.het` added: the position (not the distance)
of the nearest germline site.

## Details

`germ` must be sorted by position within each chromosome. Ties go to the
germline site on the left. Sites on a chromosome with no germline sites,
and sites to the right of the last germline site on their chromosome,
get `NA`.
[`compute_nearest()`](https://jluquette.github.io/r-scan2/reference/compute_nearest.md)
is a faster data.table version that measures distances within one table.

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
[`get_distance_distn()`](https://jluquette.github.io/r-scan2/reference/get_distance_distn.md),
[`get_training_sites_for_abmodel_by_range()`](https://jluquette.github.io/r-scan2/reference/get_training_sites_for_abmodel.md),
[`resample_germline()`](https://jluquette.github.io/r-scan2/reference/resample_germline.md)

## Examples

``` r
som <- data.frame(chr=c("1", "1", "2"), pos=c(150, 900, 40))
germ <- data.frame(chr=c("1", "1", "1", "2"), pos=c(100, 200, 1000, 10))
find_nearest_germline(som, germ, chrs=c("1", "2"))   # NA: right of the last site
#>   chr pos nearest.het
#> 1   1 150         100
#> 2   1 900        1000
#> 3   2  40          NA
```
