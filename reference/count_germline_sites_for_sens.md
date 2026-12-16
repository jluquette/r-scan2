# Count germline training sites and somatic calls per window

Counts sites in each sensitivity window, in total and split by major
(VAF of at least 0.5) and minor (VAF below 0.5) allele.
`count_germline_sites_for_sens()` counts germline training sites and
those that pass calling; `count_somatic_sites_for_sens()` counts somatic
calls.
[`add_sensitivity_covariates()`](https://jluquette.github.io/r-scan2/reference/add_sensitivity_covariates.md)
uses them to build the sensitivity window table.

## Usage

``` r
count_germline_sites_for_sens(grs, sites, seqinfo, neighborhood.tiles)

count_somatic_sites_for_sens(grs, sites, seqinfo, neighborhood.tiles)
```

## Arguments

- grs:

  [GenomicRanges::GRanges](https://rdrr.io/pkg/GenomicRanges/man/GRanges-class.html)
  of windows, in genome order.

- sites:

  A
  [data.table::data.table](https://rdrr.io/pkg/data.table/man/data.table.html)
  of sites with columns `chr`, `pos` and `af`, and for
  `count_germline_sites_for_sens()` also `training.pass`. Filter it to
  one mutation type first, and to training sites (germline) or passing
  calls (somatic).

- seqinfo:

  The genome's
  [GenomeInfoDb::Seqinfo](https://rdrr.io/pkg/Seqinfo/man/Seqinfo-class.html),
  as from
  [`genome_string_to_seqinfo_object()`](https://jluquette.github.io/r-scan2/reference/genome_string_to_seqinfo_object.md).

- neighborhood.tiles:

  Size of the neighborhood for the rolling sum, in windows on each side.

## Value

A
[data.table::data.table](https://rdrr.io/pkg/data.table/man/data.table.html)
with one row per window. `count_germline_sites_for_sens()`: columns
`n.training`, `n.training.maj`, `n.training.min`, `n.training.passed`,
`n.training.passed.maj`, `n.training.passed.min` and
`n.training.neighborhood`. `count_somatic_sites_for_sens()`: `n.calls`,
`n.calls.maj`, `n.calls.min` and `n.neighborhood`.

## Details

A site is counted in every window it overlaps. Both also give a rolling
sum of the total count over neighboring windows, which quantifies how
much nearby data the AB model has. It uses
[`stats::filter()`](https://rdrr.io/r/stats/filter.html) with
`2 * neighborhood.tiles` weights, so the sum for a window covers the
`neighborhood.tiles - 1` windows before it, itself and the
`neighborhood.tiles` windows after it; it is `NA` near the ends of the
table. VAF is used to split alleles, though allele balance is probably a
better indicator of amplification imbalance.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other sensitivity and mutation burden:
[`assess_covariate()`](https://jluquette.github.io/r-scan2/reference/assess_covariate.md),
[`compute_spatial_sensitivity_abmodel()`](https://jluquette.github.io/r-scan2/reference/compute_spatial_sensitivity_abmodel.md),
[`estimate_burden_by_spatial_sensitivity()`](https://jluquette.github.io/r-scan2/reference/estimate_burden_by_spatial_sensitivity.md),
[`experimental_mutburden_estimators()`](https://jluquette.github.io/r-scan2/reference/experimental_mutburden_estimators.md),
[`model_somatic_sensitivity()`](https://jluquette.github.io/r-scan2/reference/model_somatic_sensitivity.md),
[`select_muttype_and_alleletype()`](https://jluquette.github.io/r-scan2/reference/select_muttype_and_alleletype.md),
[`sim_negbin_estimator()`](https://jluquette.github.io/r-scan2/reference/sim_negbin_estimator.md),
[`somatic_sensitivity()`](https://jluquette.github.io/r-scan2/reference/somatic_sensitivity.md)

## Examples

``` r
sqi <- genome_string_to_seqinfo_object("hs37d5")
windows <- GenomicRanges::GRanges("22",
    IRanges::IRanges(start=c(1, 1001, 2001, 3001), width=1000), seqinfo=sqi)
sites <- data.table::data.table(chr="22", pos=c(10L, 500L, 1500L, 2600L, 2700L),
    af=c(0.6, 0.3, 0.5, 0.1, 0.9), training.pass=c(TRUE, FALSE, TRUE, TRUE, FALSE))
count_germline_sites_for_sens(windows, sites, sqi, neighborhood.tiles=1)
#>    n.training n.training.maj n.training.min n.training.passed
#>         <int>          <int>          <int>             <int>
#> 1:          2              1              1                 1
#> 2:          1              1              0                 1
#> 3:          2              1              1                 1
#> 4:          0              0              0                 0
#>    n.training.passed.maj n.training.passed.min n.training.neighborhood
#>                    <int>                 <int>                   <int>
#> 1:                     1                     0                       3
#> 2:                     1                     0                       3
#> 3:                     0                     1                       2
#> 4:                     0                     0                      NA
count_somatic_sites_for_sens(windows, sites, sqi, neighborhood.tiles=1)
#>    n.calls n.calls.maj n.calls.min n.neighborhood
#>      <int>       <int>       <int>          <int>
#> 1:       2           1           1              3
#> 2:       1           1           0              3
#> 3:       2           1           1              2
#> 4:       0           0           0             NA
```
