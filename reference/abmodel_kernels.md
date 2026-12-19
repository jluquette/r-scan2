# Allele balance model kernels, likelihoods and estimators

The allele balance (AB) model's covariance is
`exp(a) k(r; b) + exp(c) k(r; d)` for positions `r` apart, with one
kernel shape `k` for both components:

## Usage

``` r
abmodel_kernels()

abmodel_fit_kernel(fit)

abmodel_estimator(fit, estimator = getOption("scan2.ab.estimator", "auto"))
```

## Arguments

- fit:

  A one-row data.frame of fitted parameters (a row of `ab.fits`).

- estimator:

  `"auto"`, `"kalman"` or `"per_site"`.

## Value

`abmodel_kernels()`: a character vector. `abmodel_fit_kernel()`,
`abmodel_estimator()`: a string.

## Details

- `"gaussian"`: `exp(-r^2/l^2)`, SCAN2's original kernel.

- `"matern12"`, `"matern32"`, `"matern52"`: Matern kernels with nu =
  1/2, 3/2, 5/2; `"matern52"` is the smoothest and closest to the
  Gaussian. Matern kernels have heavier tails than the Gaussian.

The model's log-likelihood can be computed two ways (`likelihood`):

- `"tiles"`: dense Laplace approximation, independently in tiles of
  consecutive training SNPs (SCAN2's original approximation; any
  kernel).

- `"kalman"`: Laplace approximation on whole chromosomes by Kalman
  filter and smoother, in time linear in the number of SNPs. Matern
  kernels only: the Gaussian kernel has no exact state-space form.

AB at candidate sites can be estimated two ways (`estimator`, option
`scan2.ab.estimator`):

- `"per_site"`: for each site, the Laplace approximation on the nearby
  training SNPs
  ([`infer_gp1()`](https://jluquette.github.io/r-scan2/reference/infer_gp1.md)).

- `"kalman"`: one Kalman smoother pass per chromosome over all its
  training SNPs
  ([`infer_gp_kalman()`](https://jluquette.github.io/r-scan2/reference/infer_gp_kalman.md)).
  Matern kernels only.

- `"auto"` (the default): `"kalman"` for fits with a Matern kernel,
  `"per_site"` for the Gaussian.

The kernel is stored with the fit (column `kernel` of the fits; fits
without it are Gaussian), and AB estimation always uses the fit's
kernel.

`abmodel_kernels()` lists the kernel names; `abmodel_fit_kernel()`
returns a fit's kernel; `abmodel_estimator()` resolves the estimator for
a fit.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other allele balance model: gaussian process fitting:
[`K_func()`](https://jluquette.github.io/r-scan2/reference/K_func.md),
[`abmodel_approx_ctx()`](https://jluquette.github.io/r-scan2/reference/abmodel_approx_logp.md),
[`abmodel_downsample_hsnps()`](https://jluquette.github.io/r-scan2/reference/abmodel_downsample_hsnps.md),
[`abmodel_fit_gradient()`](https://jluquette.github.io/r-scan2/reference/abmodel_fit_gradient.md),
[`abmodel_fit_one_chrom()`](https://jluquette.github.io/r-scan2/reference/abmodel_fit_one_chrom.md),
[`abmodel_logq()`](https://jluquette.github.io/r-scan2/reference/abmodel_logq.md),
[`abmodel_mode()`](https://jluquette.github.io/r-scan2/reference/abmodel_mode.md),
[`abmodel_refine_parameter_space()`](https://jluquette.github.io/r-scan2/reference/abmodel_refine_parameter_space.md),
[`abmodel_sample()`](https://jluquette.github.io/r-scan2/reference/abmodel_sample.md),
[`abmodel_shrink_parameter_space()`](https://jluquette.github.io/r-scan2/reference/abmodel_shrink_parameter_space.md),
[`alg3_2_2()`](https://jluquette.github.io/r-scan2/reference/alg3_2_2.md),
[`infer_gp_block()`](https://jluquette.github.io/r-scan2/reference/infer_gp1.md),
[`infer_gp_kalman()`](https://jluquette.github.io/r-scan2/reference/infer_gp_kalman.md)

## Examples

``` r
abmodel_kernels()
#> [1] "matern52" "matern32" "matern12" "gaussian"
abmodel_fit_kernel(data.frame(a=-2, b=500, c=0.7, d=20000))
#> [1] "gaussian"
abmodel_estimator(data.frame(a=-2, b=500, c=0.7, d=20000, kernel="matern52"))
#> [1] "kalman"
```
