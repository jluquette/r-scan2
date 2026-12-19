# Covariance function of the allele balance model

The covariance between the latent allele balance at positions `x` and
`y`: the sum of two squared exponential kernels,
`exp(a - (x - y)^2 / b^2) + exp(c - (x - y)^2 / d^2)`. `exp(a)` and
`exp(c)` are the variances of the two components and `b` and `d` (in
base pairs) their length scales.

## Usage

``` r
K_func(x, y, a, b, c, d)
```

## Arguments

- x, y:

  Positions (vectors are recycled).

- a, b, c, d:

  Model parameters, as in the `ab.fits` slot of a
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object.

## Value

A numeric vector of covariances.

## Details

It matches the kernel in the compiled fitting code.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other allele balance model: gaussian process fitting:
[`abmodel_approx_ctx()`](https://jluquette.github.io/r-scan2/reference/abmodel_approx_logp.md),
[`abmodel_downsample_hsnps()`](https://jluquette.github.io/r-scan2/reference/abmodel_downsample_hsnps.md),
[`abmodel_fit_gradient()`](https://jluquette.github.io/r-scan2/reference/abmodel_fit_gradient.md),
[`abmodel_fit_one_chrom()`](https://jluquette.github.io/r-scan2/reference/abmodel_fit_one_chrom.md),
[`abmodel_kernels()`](https://jluquette.github.io/r-scan2/reference/abmodel_kernels.md),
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
x <- example_scan2()
fit <- x@ab.fits
# Covariance with a site at 0, from 0 to 50 kb away
d <- seq(0, 50000, by=1000)
plot(d, K_func(d, 0, fit$a, fit$b, fit$c, fit$d), type="l",
    xlab="distance (bp)", ylab="covariance")
```
