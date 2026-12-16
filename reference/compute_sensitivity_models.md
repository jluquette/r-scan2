# Model spatial sensitivity and estimate burden from it

Fits models that predict, for every tile of the genome, the sensitivity
to somatic mutations, then uses the predictions to estimate mutation
burden. It is the last step of the SCAN2 pipeline and needs the tile
table from
[`add_sensitivity_covariates()`](https://jluquette.github.io/r-scan2/reference/add_sensitivity_covariates.md).

## Usage

``` r
compute_sensitivity_models(object, seed = 0)

# S4 method for class 'SCAN2'
compute_sensitivity_models(object, seed = 0)
```

## Arguments

- object:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object with sensitivity covariates
  ([`add_sensitivity_covariates()`](https://jluquette.github.io/r-scan2/reference/add_sensitivity_covariates.md)).

- seed:

  Random seed for the hold-out split.

## Value

`object` with the columns added to the tile table (by reference) and
three elements added to `@spatial.sensitivity`: `models` (the
coefficient tables, named `snv.maj`, `snv.min`, `indel.maj`,
`indel.min`), `somatic.sensitivity` and `burden` (one element per
mutation type).

## Details

Tiles are split at random into two halves (column `hold.out`, using
`seed`); models are fitted on one half so the other can be used to
assess them. A standardized log10 single cell depth, `norm.mean.sc.dp`,
is added as a covariate. Then one binomial model per mutation type
(`snv`, `indel`) and allele (`maj`, `min`) is fitted by
[`model_somatic_sensitivity()`](https://jluquette.github.io/r-scan2/reference/model_somatic_sensitivity.md),
which adds the predicted sensitivity columns `pred.<muttype>.<allele>`
to the tile table. Only the coefficient tables of the models are kept,
because the model objects hold copies of the data (about 1 GB each for a
human genome).

Burdens are then estimated by
[`estimate_burden_by_spatial_sensitivity()`](https://jluquette.github.io/r-scan2/reference/estimate_burden_by_spatial_sensitivity.md)
and summary sensitivities by
[`somatic_sensitivity()`](https://jluquette.github.io/r-scan2/reference/somatic_sensitivity.md).

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other scan2 objects: building and pipeline steps:
[`SCAN2-class`](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md),
[`add_ab_fits()`](https://jluquette.github.io/r-scan2/reference/add_ab_fits.md),
[`add_binned_counts()`](https://jluquette.github.io/r-scan2/reference/add_binned_counts.md),
[`add_cigar_data()`](https://jluquette.github.io/r-scan2/reference/add_cigar_data.md),
[`add_depth_profile()`](https://jluquette.github.io/r-scan2/reference/add_depth_profile.md),
[`add_sensitivity_covariates()`](https://jluquette.github.io/r-scan2/reference/add_sensitivity_covariates.md),
[`call_mutations()`](https://jluquette.github.io/r-scan2/reference/call_mutations.md),
[`compute_ab_estimates()`](https://jluquette.github.io/r-scan2/reference/compute_ab_estimates.md),
[`compute_ab_fits()`](https://jluquette.github.io/r-scan2/reference/compute_ab_fits.md),
[`compute_excess_cigar_scores()`](https://jluquette.github.io/r-scan2/reference/compute_excess_cigar_scores.md),
[`compute_fdr()`](https://jluquette.github.io/r-scan2/reference/compute_fdr.md),
[`compute_fdr_prior_data()`](https://jluquette.github.io/r-scan2/reference/compute_fdr_prior_data.md),
[`compute_models()`](https://jluquette.github.io/r-scan2/reference/compute_models.md),
[`compute_mutburden()`](https://jluquette.github.io/r-scan2/reference/compute_mutburden.md),
[`compute_static_filters()`](https://jluquette.github.io/r-scan2/reference/compute_static_filters.md),
[`concat()`](https://jluquette.github.io/r-scan2/reference/concat.md),
[`get_rscan2_version()`](https://jluquette.github.io/r-scan2/reference/get_rscan2_version.md),
[`make_scan()`](https://jluquette.github.io/r-scan2/reference/make_scan.md),
[`parse_static_filter_params()`](https://jluquette.github.io/r-scan2/reference/parse_static_filter_params.md),
[`read_and_annotate_integrated_table()`](https://jluquette.github.io/r-scan2/reference/read_and_annotate_integrated_table.md),
[`read_config()`](https://jluquette.github.io/r-scan2/reference/read_config.md),
[`read_integrated_table()`](https://jluquette.github.io/r-scan2/reference/read_integrated_table.md),
[`update_static_filter_params()`](https://jluquette.github.io/r-scan2/reference/update_static_filter_params.md)

## Examples

``` r
x <- example_scan2()
# data.table::copy() keeps the example object unchanged; the tiny example
# data also cause model fitting warnings
y <- suppressWarnings(compute_sensitivity_models(data.table::copy(x)))
#> Computing models..
#> Inferring burden..
#> Summarizing..
y@spatial.sensitivity$models$snv.maj
#>                                  Estimate   Std. Error     z value   Pr(>|z|)
#> (Intercept)                 -1.057449e+04 6.009210e+05 -0.01759714 0.98596024
#> abs(gp.mu)                  -1.563887e+00 9.970259e-01 -1.56855251 0.11675224
#> bases.gt.snv.sc.min.dp       1.045316e+01 6.009210e+02  0.01739523 0.98612131
#> bases.gt.snv.bulk.min.dp     1.107418e-01 1.560751e-01  0.70954208 0.47798815
#> snv.n.training.neighborhood  8.799366e-02 9.992541e-02  0.88059340 0.37853793
#> gp.sd                        1.590453e+01 8.159195e+00  1.94927702 0.05126235
#> mean.sc.dp                   4.131416e-02 5.345492e-02  0.77287855 0.43959426
#> norm.mean.sc.dp              6.825923e-01 3.809945e+00  0.17916067 0.85781155
y@spatial.sensitivity$somatic.sensitivity
#> $snv
#>                                 both          maj          min
#> germline.training       1.423027e-02 2.793296e-02 2.551020e-03
#> predicted.somatic.mean  1.516714e-02 2.624830e-02 2.606112e-12
#> predicted.somatic.stdev 3.983087e-02 7.050586e-02 3.045310e-13
#> predicted.somatic.q25   3.019922e-07 3.042818e-14 2.406562e-12
#> predicted.somatic.q75   1.336036e-02 2.319716e-02 2.784796e-12
#> 
#> $indel
#>                                 both          maj          min
#> germline.training       0.000000e+00 0.000000e+00 0.000000e+00
#> predicted.somatic.mean  7.757724e-12 7.740430e-12 7.735322e-12
#> predicted.somatic.stdev 2.840313e-13 1.760266e-13 4.033911e-13
#> predicted.somatic.q25   7.542996e-12 7.627153e-12 7.491721e-12
#> predicted.somatic.q75   7.917417e-12 7.850947e-12 7.953412e-12
#> 
```
