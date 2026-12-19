# Approximate log-likelihood of the allele balance model, any kernel or likelihood

The Laplace approximation of the allele balance model's log-likelihood
at each parameter set, computed with Newton's method from zero, by tiles
or on whole chromosomes by Kalman filter (see
[`abmodel_kernels()`](https://jluquette.github.io/r-scan2/reference/abmodel_kernels.md)).

## Usage

``` r
abmodel_logq(
  hsnps,
  params,
  likelihood = c("kalman", "tiles"),
  kernel = "matern52",
  n.threads = scan2_threads()
)
```

## Arguments

- hsnps:

  Training SNPs sorted by position with columns `pos`, `phased.hap1`,
  `phased.hap2`, and `tile.id` for the tiles likelihood (as
  [`abmodel_downsample_hsnps()`](https://jluquette.github.io/r-scan2/reference/abmodel_downsample_hsnps.md)
  gives).

- params:

  A data.frame or matrix with columns `a`, `b`, `c`, `d` (b, d in bp).

- likelihood:

  `"kalman"` or `"tiles"`.

- kernel:

  One of
  [`abmodel_kernels()`](https://jluquette.github.io/r-scan2/reference/abmodel_kernels.md).

- n.threads:

  Number of threads.

## Value

The log-likelihood of each row of `params`.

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
[`abmodel_kernels()`](https://jluquette.github.io/r-scan2/reference/abmodel_kernels.md),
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
hsnps <- x@gatk[training.site == TRUE & muttype == "snv"]
abmodel_logq(hsnps, data.frame(a=-2, b=500, c=0.7, d=20000), likelihood="kalman", kernel="matern52")
#> [1] -13807.94
```
