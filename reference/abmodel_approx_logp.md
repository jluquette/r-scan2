# Approximate log-likelihood of the allele balance model

`abmodel_approx_logp()` returns the approximate log-likelihood of the
training SNPs' haplotype read counts under the allele balance model with
parameters `a`, `b`, `c` and `d` (see
[`abmodel_fit_one_chrom()`](https://jluquette.github.io/r-scan2/reference/abmodel_fit_one_chrom.md)).
It runs in compiled code. `abmodel_approx_ctx()` allocates the data and
working memory it needs.

## Usage

``` r
abmodel_approx_ctx(x, y, d, hsnp.chunksize = 100)

abmodel_approx_logp(
  a,
  b,
  c,
  d,
  ctx,
  max.it = 50L,
  verbose = FALSE,
  kernel = "gaussian"
)
```

## Arguments

- x:

  Positions of the training SNPs, sorted.

- y:

  Read counts on haplotype 1.

- hsnp.chunksize:

  Number of SNPs per block.

- a, b, c, d:

  Model parameters (see
  [`K_func()`](https://jluquette.github.io/r-scan2/reference/K_func.md)).
  In `abmodel_approx_ctx()`, `d` is instead the total read count (depth)
  of each SNP.

- ctx:

  Data and working memory from `abmodel_approx_ctx()`.

- max.it:

  Maximum number of Newton iterations to find the mode.

- verbose:

  If `TRUE`, the compiled code prints details.

## Value

`abmodel_approx_logp()`: the approximate log-likelihood, a single
number.

`abmodel_approx_ctx()`: a list of `hsnp.chunksize` (integer), `x`, `y`,
`d` and zeroed working vectors `U`, `V`, `B`, `sqrtW` (length
`hsnp.chunksize`) and `K`, `A` (length `hsnp.chunksize^2`).

## Details

The likelihood integrates over the latent allele balance with a Laplace
approximation. To keep the matrices small, the SNPs are split into
consecutive blocks of `hsnp.chunksize` and the block log-likelihoods are
summed, ignoring correlation between blocks.

The working vectors in `ctx` are overwritten in place and, after a call,
hold the results for the last block, including the mode of the Laplace
approximation in `ctx$B`. With `hsnp.chunksize` at least the number of
SNPs there is one block, and
[`alg3_2_2()`](https://jluquette.github.io/r-scan2/reference/alg3_2_2.md)
can use that mode. Use with caution: because `ctx` is changed in place,
copies of it share the buffers.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other allele balance model: gaussian process fitting:
[`K_func()`](https://jluquette.github.io/r-scan2/reference/K_func.md),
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
hsnps <- x@gatk[training.site == TRUE & muttype == "snv"]
ctx <- abmodel_approx_ctx(x=hsnps$pos, y=hsnps$phased.hap1,
    d=hsnps$phased.hap1 + hsnps$phased.hap2, hsnp.chunksize=100)
fit <- x@ab.fits
abmodel_approx_logp(a=fit$a, b=fit$b, c=fit$c, d=fit$d, ctx=ctx)
#> [1] -13768.04
```
