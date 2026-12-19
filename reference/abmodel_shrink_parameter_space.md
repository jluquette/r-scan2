# New parameter ranges from the best parameter sets

Returns the range of each allele balance model parameter among the
`top.n` parameter sets with the highest log-likelihood: the search space
of the next refinement step in
[`abmodel_fit_one_chrom()`](https://jluquette.github.io/r-scan2/reference/abmodel_fit_one_chrom.md).

## Usage

``` r
abmodel_shrink_parameter_space(logp.samples, top.n = 50)
```

## Arguments

- logp.samples:

  A data.frame with columns `a`, `b`, `c`, `d` and `logp`, in that
  order, as from
  [`abmodel_sample()`](https://jluquette.github.io/r-scan2/reference/abmodel_sample.md).

- top.n:

  Number of best sets to use.

## Value

A 2-row matrix with columns `a`, `b`, `c` and `d`: minimum and maximum
of `a` and `c`, and of `log10(b)` and `log10(d)`.

## Details

The two kernel components of
[`K_func()`](https://jluquette.github.io/r-scan2/reference/K_func.md)
are interchangeable, so each set is first written with `b < d` (swapping
`(a, b)` with `(c, d)` where needed): the first component is always the
shorter-range one.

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
[`abmodel_sample()`](https://jluquette.github.io/r-scan2/reference/abmodel_sample.md),
[`alg3_2_2()`](https://jluquette.github.io/r-scan2/reference/alg3_2_2.md),
[`infer_gp_block()`](https://jluquette.github.io/r-scan2/reference/infer_gp1.md),
[`infer_gp_kalman()`](https://jluquette.github.io/r-scan2/reference/infer_gp_kalman.md)

## Examples

``` r
x <- example_scan2()
hsnps <- x@gatk[training.site == TRUE & muttype == "snv"]
ctx <- abmodel_approx_ctx(x=hsnps$pos, y=hsnps$phased.hap1,
    d=hsnps$phased.hap1 + hsnps$phased.hap2)
samples <- abmodel_sample(n=20, ctx=ctx, seed=1)
abmodel_shrink_parameter_space(samples, top.n=5)
#>              a        b          c        d
#> [1,] -1.844320 2.336988 -6.3638886 3.032067
#> [2,]  1.085507 3.654747  0.1042061 5.457358
```
