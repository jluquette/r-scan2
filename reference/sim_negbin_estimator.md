# Experimental mutation burden estimators from sensitivity strata

Four experimental ways to estimate the total number of somatic
mutations, correcting for detection sensitivity, from a table of
sensitivity strata. They are applied by
[`estimate_burden_by_spatial_sensitivity()`](https://jluquette.github.io/r-scan2/reference/estimate_burden_by_spatial_sensitivity.md);
SCAN2's reported burden comes from
[`compute_mutburden()`](https://jluquette.github.io/r-scan2/reference/compute_mutburden.md)
instead.

## Usage

``` r
sim_negbin_estimator(strat.tab, n.sims)

poisson_estimator(strat.tab)

negbin_estimator(strat.tab)

mean_estimator(strat.tab)
```

## Arguments

- strat.tab:

  A sensitivity strata table from
  [`stratify_tiles_by_somatic_sensitivity()`](https://jluquette.github.io/r-scan2/reference/select_muttype_and_alleletype.md),
  with columns `pred`, `sens`, `ntotal`, `ncalls` and `n`.

- n.sims:

  Number of simulations.

## Value

A list with element `burden`, the estimated number of mutations in the
stratified windows, plus:

- `sim_negbin_estimator()`: `n.sims`, `mean`, `median`, `ci95` and
  `ci.99` (quantiles) and `sims`, the simulated totals.

- `poisson_estimator()`, `negbin_estimator()`: `model`, the fitted model
  or `NULL`.

- `mean_estimator()`: `rate.per.tile.per.sens.bin` and `rate.per.tile`.

When no stratum is usable, `burden` is 0 (`NaN` for `mean_estimator()`);
`negbin_estimator()` also returns 0 when there are no calls or the fit
fails.

## Details

The genome is first split into (non-contiguous) strata of similar
predicted sensitivity (see
[`stratify_tiles_by_somatic_sensitivity()`](https://jluquette.github.io/r-scan2/reference/select_muttype_and_alleletype.md)).
Only strata with measured sensitivity above 0 and at least one germline
site are used to fit; the extrapolation is to all windows, at 100%
sensitivity. In order from worst to best, according to the author:

1.  `sim_negbin_estimator()`: in each stratum with `ncalls > 0`,
    simulate the missed mutations as `NegBin(size=ncalls, prob=sens)`
    and add the calls; sum over strata. Strata with no calls contribute
    0, since the negative binomial needs `size > 0`.

2.  `poisson_estimator()`: Poisson regression of `ncalls` on `sens` with
    offset `log(n)`, i.e. the mutation rate per window as a function of
    sensitivity; predicts the count for all windows at `sens = 1`.
    Assumes that sensitivity is independent of any spatial bias in where
    mutations occur.

3.  `negbin_estimator()`: the same with a negative binomial regression
    ([`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html)),
    which adds overdispersion.

4.  `mean_estimator()`: the mean over strata of `ncalls / sens / n`, the
    sensitivity-corrected rate per window, times the number of windows.
    Strata with no or zero prediction are excluded.

Caveats: with few calls, the regressions can fail if the calls fall in
low-sensitivity strata, and both count models imply an exponential
relationship between sensitivity and call rate when it should be linear.
The mean estimator assumes every window has the same rate and is skewed
by calls in low-sensitivity or small strata. A regression that fails to
fit gives a `NULL` model.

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
[`select_muttype_and_alleletype()`](https://jluquette.github.io/r-scan2/reference/select_muttype_and_alleletype.md),
[`somatic_sensitivity()`](https://jluquette.github.io/r-scan2/reference/somatic_sensitivity.md)

## Examples

``` r
strat <- data.table::data.table(pred=c(0.2, 0.4, 0.6, 0.8),
    npass=c(2, 8, 30, 70), ntotal=c(10, 20, 50, 90),
    sens=c(0.2, 0.4, 0.6, 0.78), ncalls=c(1, 3, 6, 10),
    n=c(100, 300, 400, 200))
set.seed(1)
sim_negbin_estimator(strat, n.sims=1000)$burden
#> [1] 35.357
poisson_estimator(strat)$burden
#>        1 
#> 102.0386 
negbin_estimator(strat)$burden
#> Warning: iteration limit reached
#> Warning: iteration limit reached
#>        1 
#> 102.0352 
mean_estimator(strat)$burden
#> [1] 41.02564
```
