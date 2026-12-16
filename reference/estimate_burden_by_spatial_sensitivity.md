# Experimental mutation burden estimates from spatial sensitivity

Estimates the total somatic mutation burden of one mutation type by the
four experimental estimators of
[`sim_negbin_estimator()`](https://jluquette.github.io/r-scan2/reference/sim_negbin_estimator.md),
using the spatial sensitivity model.
[`compute_sensitivity_models()`](https://jluquette.github.io/r-scan2/reference/compute_sensitivity_models.md)
stores the result in `object@spatial.sensitivity$burden`.

## Usage

``` r
estimate_burden_by_spatial_sensitivity(
  object,
  data = object@spatial.sensitivity$data,
  muttype = c("snv", "indel"),
  n.sims = 10000,
  stratify.sensitivity.digits = 2,
  random.seed = 0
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

- n.sims:

  Number of simulations for
  [`sim_negbin_estimator()`](https://jluquette.github.io/r-scan2/reference/sim_negbin_estimator.md).

- stratify.sensitivity.digits:

  Number of decimals to which predicted sensitivity is rounded to form
  strata.

- random.seed:

  Random seed, set while running.

## Value

A list with `muttype`, `random.seed`, `strat.tabs` (the three strata
tables, named `both`, `maj` and `min`) and one element per estimator:
`sim.negbin.estimates`, `poisson.estimates`, `negbin.estimates` and
`mean.estimates`. Each of these is a list of the estimator's results for
`both`, `maj` and `min`, plus `equal.burden`.

## Details

The windows are stratified by predicted sensitivity with
[`stratify_tiles_by_somatic_sensitivity()`](https://jluquette.github.io/r-scan2/reference/select_muttype_and_alleletype.md)
for the major allele, the minor allele and both. Each estimator is
applied to each table. An additional `equal.burden` estimate is twice
the major allele estimate: it assumes the same number of mutations on
both alleles, which avoids the noisy low sensitivity on the minor
allele. Here "major" and "minor" mean the more and less amplified allele
at each position, not the maternal or paternal allele.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other sensitivity and mutation burden:
[`assess_covariate()`](https://jluquette.github.io/r-scan2/reference/assess_covariate.md),
[`compute_spatial_sensitivity_abmodel()`](https://jluquette.github.io/r-scan2/reference/compute_spatial_sensitivity_abmodel.md),
[`count_germline_sites_for_sens()`](https://jluquette.github.io/r-scan2/reference/count_germline_sites_for_sens.md),
[`experimental_mutburden_estimators()`](https://jluquette.github.io/r-scan2/reference/experimental_mutburden_estimators.md),
[`model_somatic_sensitivity()`](https://jluquette.github.io/r-scan2/reference/model_somatic_sensitivity.md),
[`select_muttype_and_alleletype()`](https://jluquette.github.io/r-scan2/reference/select_muttype_and_alleletype.md),
[`sim_negbin_estimator()`](https://jluquette.github.io/r-scan2/reference/sim_negbin_estimator.md),
[`somatic_sensitivity()`](https://jluquette.github.io/r-scan2/reference/somatic_sensitivity.md)

## Examples

``` r
x <- example_scan2()
b <- estimate_burden_by_spatial_sensitivity(x, muttype="snv", n.sims=100)
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
b$poisson.estimates$equal.burden
#>            1 
#> 3.870281e-08 
```
