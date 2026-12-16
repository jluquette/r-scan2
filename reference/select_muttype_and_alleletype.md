# Spatial sensitivity by predicted sensitivity stratum

Groups the genome's sensitivity windows by their predicted somatic
sensitivity and, in each group, measures the actual sensitivity on
germline training sites and counts somatic calls. Use it to check the
sensitivity model, and as the input of the experimental burden
estimators.

## Usage

``` r
select_muttype_and_alleletype(
  object,
  data = object@spatial.sensitivity$data,
  muttype = c("snv", "indel"),
  alleletype = c("both", "maj", "min")
)

assess_predicted_somatic_sensitivity(
  object,
  muttype = c("snv", "indel"),
  alleletype = c("both", "maj", "min")
)

stratify_tiles_by_somatic_sensitivity(
  object,
  data = object@spatial.sensitivity$data,
  muttype = c("snv", "indel"),
  alleletype = c("both", "maj", "min"),
  stratify.sensitivity.digits = 2
)
```

## Arguments

- object:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object on which
  [`compute_sensitivity_models()`](https://jluquette.github.io/r-scan2/reference/compute_sensitivity_models.md)
  has been run.

- data:

  The sensitivity window table; by default
  `object@spatial.sensitivity$data`. Give `data` instead of `object` to
  use another table.

- muttype:

  `"snv"` or `"indel"`.

- alleletype:

  `"both"`, `"maj"` (major allele) or `"min"` (minor allele).

- stratify.sensitivity.digits:

  Number of decimals to which predicted sensitivity is rounded to form
  strata.

## Value

A
[data.table::data.table](https://rdrr.io/pkg/data.table/man/data.table.html).
`select_muttype_and_alleletype()`: one row per window with columns
`hold.out`, `pred`, `npass`, `ntotal` and `ncalls`. The other two: one
row per stratum, ordered by `pred`, with columns `pred`, `npass`,
`ntotal`, `sens` (`npass/ntotal`, `NaN` when a stratum has no training
sites), `ncalls` and `n` (number of windows). Windows with no prediction
form a stratum with `pred = NA`.

## Details

`select_muttype_and_alleletype()` extracts, for one mutation type and
allele type, the columns `hold.out`, `pred` (predicted sensitivity),
`npass` and `ntotal` (training sites called and total) and `ncalls`
(somatic calls). For `alleletype="both"`, `pred` is the mean of the
major and minor allele predictions, which assumes that mutations are
equally likely on either allele; this is not always true (e.g. balancer
chromosomes, perhaps Barr bodies).

`stratify_tiles_by_somatic_sensitivity()` rounds `pred` to
`stratify.sensitivity.digits` decimals and sums over windows with the
same value. More digits follow the model more closely but split the
genome into smaller strata with fewer sites each, which makes the
measured sensitivity noisier; 2 works well in practice.

`assess_predicted_somatic_sensitivity()` stratifies only the held-out
windows, which were not used to fit the model, so that predicted and
measured sensitivity can be compared fairly.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other sensitivity and mutation burden:
[`assess_covariate()`](https://jluquette.github.io/r-scan2/reference/assess_covariate.md),
[`compute_spatial_sensitivity_abmodel()`](https://jluquette.github.io/r-scan2/reference/compute_spatial_sensitivity_abmodel.md),
[`count_germline_sites_for_sens()`](https://jluquette.github.io/r-scan2/reference/count_germline_sites_for_sens.md),
[`estimate_burden_by_spatial_sensitivity()`](https://jluquette.github.io/r-scan2/reference/estimate_burden_by_spatial_sensitivity.md),
[`experimental_mutburden_estimators()`](https://jluquette.github.io/r-scan2/reference/experimental_mutburden_estimators.md),
[`model_somatic_sensitivity()`](https://jluquette.github.io/r-scan2/reference/model_somatic_sensitivity.md),
[`sim_negbin_estimator()`](https://jluquette.github.io/r-scan2/reference/sim_negbin_estimator.md),
[`somatic_sensitivity()`](https://jluquette.github.io/r-scan2/reference/somatic_sensitivity.md)

## Examples

``` r
x <- example_scan2()
head(select_muttype_and_alleletype(x, muttype="snv", alleletype="maj"))
#>    hold.out  pred npass ntotal ncalls
#>       <int> <num> <int>  <int>  <int>
#> 1:        1    NA     0      0      0
#> 2:        0    NA     0      0      0
#> 3:        0    NA     0      0      0
#> 4:        1    NA     0      0      0
#> 5:        1    NA     0      0      0
#> 6:        0    NA     0      0      0
head(stratify_tiles_by_somatic_sensitivity(x, muttype="snv", alleletype="maj"))
#>     pred npass ntotal        sens ncalls     n
#>    <num> <int>  <int>       <num>  <int> <int>
#> 1:  0.00     1    155 0.006451613      0 10812
#> 2:  0.01     3     84 0.035714286      0   190
#> 3:  0.02     3     40 0.075000000      0   102
#> 4:  0.03     1     19 0.052631579      0    81
#> 5:  0.04     0     16 0.000000000      0    60
#> 6:  0.05     0      7 0.000000000      0    44
head(assess_predicted_somatic_sensitivity(x, muttype="snv", alleletype="maj"))
#>     pred npass ntotal       sens ncalls     n
#>    <num> <int>  <int>      <num>  <int> <int>
#> 1:  0.00     1     90 0.01111111      0  5468
#> 2:  0.01     3     38 0.07894737      0    95
#> 3:  0.02     2     17 0.11764706      0    45
#> 4:  0.03     0      9 0.00000000      0    43
#> 5:  0.04     0      7 0.00000000      0    26
#> 6:  0.05     0      4 0.00000000      0    27
```
