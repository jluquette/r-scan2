# Model somatic sensitivity across the genome

Fits a logistic regression that predicts, for each genomic window, the
fraction of germline heterozygous training sites that SCAN2 would call.
Since germline sites are called with the same model as somatic
mutations, this predicts somatic calling sensitivity in every window,
including windows with few or no germline sites. Used by
[`compute_sensitivity_models()`](https://jluquette.github.io/r-scan2/reference/compute_sensitivity_models.md).

## Usage

``` r
model_somatic_sensitivity(
  tiles,
  muttype = c("snv", "indel"),
  alleletype = c("maj", "min"),
  sex.chroms = c(),
  random.seed = 0
)
```

## Arguments

- tiles:

  A
  [data.table::data.table](https://rdrr.io/pkg/data.table/man/data.table.html)
  of sensitivity windows, like `object@spatial.sensitivity$data` (see
  [`add_sensitivity_covariates()`](https://jluquette.github.io/r-scan2/reference/add_sensitivity_covariates.md)
  and
  [`compute_sensitivity_models()`](https://jluquette.github.io/r-scan2/reference/compute_sensitivity_models.md)),
  including `hold.out` and `norm.mean.sc.dp`. A prediction column is
  added to it by reference.

- muttype:

  `"snv"` or `"indel"`.

- alleletype:

  `"maj"` (major allele) or `"min"` (minor allele).

- sex.chroms:

  Names of sex chromosomes for which an indicator column `is.<chrom>`
  exists in `tiles`; each becomes a covariate.

- random.seed:

  Random seed set while fitting, in case
  [`stats::glm()`](https://rdrr.io/r/stats/glm.html) is not
  deterministic.

## Value

The fitted [`stats::glm()`](https://rdrr.io/r/stats/glm.html) model. As
a side effect, the column `pred.<muttype>.<alleletype>`, the predicted
sensitivity (between 0 and 1, `NA` where the covariates are missing), is
added to `tiles` by reference.

## Details

The response is the number of training sites that pass versus fail in
each window, for one mutation type and one allele (major or minor). The
covariates are `abs(gp.mu)` and `gp.sd` (the AB model's mean and
uncertainty), the number of bases meeting the single cell and bulk depth
cutoffs, the number of training sites in neighboring windows,
`mean.sc.dp` and its standardized log `norm.mean.sc.dp`, and an
indicator for each sex chromosome in `sex.chroms`. The model is fit on
windows with `hold.out == FALSE`; predictions are made for all windows,
so assess the model on the held-out windows only (see
[`assess_predicted_somatic_sensitivity()`](https://jluquette.github.io/r-scan2/reference/select_muttype_and_alleletype.md)).

"Major" and "minor" alleles are the more and less amplified alleles at a
site, judged from the training site's VAF (at least or below 0.5).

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
[`select_muttype_and_alleletype()`](https://jluquette.github.io/r-scan2/reference/select_muttype_and_alleletype.md),
[`sim_negbin_estimator()`](https://jluquette.github.io/r-scan2/reference/sim_negbin_estimator.md),
[`somatic_sensitivity()`](https://jluquette.github.io/r-scan2/reference/somatic_sensitivity.md)

## Examples

``` r
x <- example_scan2()
tiles <- data.table::copy(x@spatial.sensitivity$data)
m <- model_somatic_sensitivity(tiles, muttype="snv", alleletype="maj")
#> Warning: glm.fit: algorithm did not converge
#> Warning: glm.fit: fitted probabilities numerically 0 or 1 occurred
coef(m)
#>                 (Intercept)                  abs(gp.mu) 
#>               -1.057449e+04               -1.563887e+00 
#>      bases.gt.snv.sc.min.dp    bases.gt.snv.bulk.min.dp 
#>                1.045316e+01                1.107418e-01 
#> snv.n.training.neighborhood                       gp.sd 
#>                8.799366e-02                1.590453e+01 
#>                  mean.sc.dp             norm.mean.sc.dp 
#>                4.131416e-02                6.825923e-01 
summary(tiles$pred.snv.maj)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max.     NAs 
#>  0.0000  0.0000  1.0000  0.6482  1.0000  1.0000   17846 
```
