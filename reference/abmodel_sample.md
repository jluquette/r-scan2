# Score random allele balance model parameters

Draws `n` random parameter sets and computes the approximate
log-likelihood of each with
[`abmodel_approx_logp()`](https://jluquette.github.io/r-scan2/reference/abmodel_approx_logp.md).
`a` and `c` are uniform in their ranges; `b` and `d` are log-uniform
(their ranges are given in log10 base pairs).

## Usage

``` r
abmodel_sample(
  n = 1000,
  alim = c(-7, 2),
  blim = c(2, 4),
  clim = c(-7, 2),
  dlim = c(2, 6),
  ctx,
  seed = 0,
  max.it = 50,
  verbose = FALSE
)
```

## Arguments

- n:

  Number of parameter sets.

- alim, blim, clim, dlim:

  Ranges of `a`, `log10(b)`, `c` and `log10(d)`.

- ctx:

  Data and working memory from
  [`abmodel_approx_ctx()`](https://jluquette.github.io/r-scan2/reference/abmodel_approx_logp.md).

- seed:

  Random seed, or `NULL` to leave the random number generator alone;
  then the caller must make the seed reproducible and different between
  parallel chunks.

- max.it:

  Maximum number of Newton iterations per likelihood.

- verbose:

  Passed to
  [`abmodel_approx_logp()`](https://jluquette.github.io/r-scan2/reference/abmodel_approx_logp.md).

## Value

A data.frame with `n` rows and columns `a`, `b`, `c`, `d` and `logp`,
unsorted.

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
[`abmodel_logq()`](https://jluquette.github.io/r-scan2/reference/abmodel_logq.md),
[`abmodel_mode()`](https://jluquette.github.io/r-scan2/reference/abmodel_mode.md),
[`abmodel_refine_parameter_space()`](https://jluquette.github.io/r-scan2/reference/abmodel_refine_parameter_space.md),
[`abmodel_shrink_parameter_space()`](https://jluquette.github.io/r-scan2/reference/abmodel_shrink_parameter_space.md),
[`alg3_2_2()`](https://jluquette.github.io/r-scan2/reference/alg3_2_2.md),
[`infer_gp_block()`](https://jluquette.github.io/r-scan2/reference/infer_gp1.md),
[`infer_gp_kalman()`](https://jluquette.github.io/r-scan2/reference/infer_gp_kalman.md)

## Examples

``` r
x <- example_scan2()
hsnps <- x@gatk[training.site == TRUE & muttype == "snv"]
ctx <- abmodel_approx_ctx(x=hsnps$pos, y=hsnps$phased.hap1,
    d=hsnps$phased.hap1 + hsnps$phased.hap2)
abmodel_sample(n=5, ctx=ctx, seed=1)
#>           a         b           c          d      logp
#> 1 -4.610422 6262.9561 -5.14622883   9790.322 -16346.10
#> 2 -3.650885 7750.8715 -5.41098923  74211.982 -15431.87
#> 3 -1.844320 2096.9863 -0.81679438 928163.272 -14443.02
#> 4  1.173870 1812.2916 -3.54306654   3312.384 -13992.41
#> 5 -5.184863  132.9146 -0.07142722 128759.975 -15420.86
```
