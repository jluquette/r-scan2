# Distance from each mutation to the nearest other mutation

Adds a column `nearest` to a table of mutations: the distance in base
pairs to the closest other mutation on the same chromosome (and, by
default, in the same sample). Useful for finding clustered mutations. A
faster data.table counterpart of
[`find_nearest_germline()`](https://jluquette.github.io/r-scan2/reference/find_nearest_germline.md).

## Usage

``` r
compute_nearest(muts, by.sample = TRUE)
```

## Arguments

- muts:

  A
  [data.table::data.table](https://rdrr.io/pkg/data.table/man/data.table.html)
  with columns `chr` and `pos`, and `sample` if `by.sample=TRUE`.
  Modified by reference; need not be sorted.

- by.sample:

  If `TRUE`, only compare mutations of the same sample.

## Value

`muts`, invisibly, with the numeric column `nearest` added. It is `Inf`
for a mutation alone on its chromosome (or sample).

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
[`find_nearest_germline()`](https://jluquette.github.io/r-scan2/reference/find_nearest_germline.md),
[`get_distance_distn()`](https://jluquette.github.io/r-scan2/reference/get_distance_distn.md),
[`get_training_sites_for_abmodel_by_range()`](https://jluquette.github.io/r-scan2/reference/get_training_sites_for_abmodel.md),
[`resample_germline()`](https://jluquette.github.io/r-scan2/reference/resample_germline.md)

## Examples

``` r
muts <- data.table::data.table(sample=c("a", "a", "a", "b"), chr="1",
    pos=c(1000L, 100L, 150L, 120L))
compute_nearest(muts)
#>    sample    chr   pos nearest
#>    <char> <char> <int>   <num>
#> 1:      a      1  1000     850
#> 2:      a      1   100      50
#> 3:      a      1   150      50
#> 4:      b      1   120     Inf
muts
#>    sample    chr   pos nearest
#>    <char> <char> <int>   <num>
#> 1:      a      1  1000     850
#> 2:      a      1   100      50
#> 3:      a      1   150      50
#> 4:      b      1   120     Inf
compute_nearest(muts, by.sample=FALSE)
#>    sample    chr   pos nearest
#>    <char> <char> <int>   <num>
#> 1:      a      1  1000     850
#> 2:      a      1   100      20
#> 3:      a      1   150      30
#> 4:      b      1   120      20
muts
#>    sample    chr   pos nearest
#>    <char> <char> <int>   <num>
#> 1:      a      1  1000     850
#> 2:      a      1   100      20
#> 3:      a      1   150      30
#> 4:      b      1   120      20
```
