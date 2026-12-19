# Estimate allele balance at sites by Kalman smoothing

The Kalman counterpart of
[`infer_gp1()`](https://jluquette.github.io/r-scan2/reference/infer_gp1.md):
fits the Laplace approximation on all of a chromosome's training SNPs at
once and returns the posterior mean and standard deviation of the latent
allele balance (logit scale) at each site. A site at a training SNP's
position is estimated with that SNP left out (its contribution is
removed from the posterior, the "cavity"; refitting without it agrees to
about 1% of the standard deviation). Needs a Matern kernel; the kernel
is the fit's (see
[`abmodel_kernels()`](https://jluquette.github.io/r-scan2/reference/abmodel_kernels.md)).

## Usage

``` r
infer_gp_kalman(ssnvs, fit, hsnps)
```

## Arguments

- ssnvs:

  Sites on one chromosome, with a column `pos` (need not be sorted or
  whole numbers).

- fit:

  One row of `ab.fits`: `a`, `b`, `c`, `d` and `kernel`.

- hsnps:

  The chromosome's training SNPs (`pos`, `phased.hap1`, `phased.hap2`);
  normally all of them, since the estimate at each site uses every SNP.

## Value

A matrix with columns `gp.mu` and `gp.sd`, one row per site.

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
[`abmodel_shrink_parameter_space()`](https://jluquette.github.io/r-scan2/reference/abmodel_shrink_parameter_space.md),
[`alg3_2_2()`](https://jluquette.github.io/r-scan2/reference/alg3_2_2.md),
[`infer_gp_block()`](https://jluquette.github.io/r-scan2/reference/infer_gp1.md)

## Examples

``` r
x <- example_scan2()
hsnps <- x@gatk[training.site == TRUE & muttype == "snv"]
fit <- data.frame(a=-2, b=500, c=0.7, d=20000, kernel="matern52")
infer_gp_kalman(data.frame(pos=hsnps$pos[1:3] + 1), fit, hsnps)
#>           gp.mu     gp.sd
#> [1,] -0.1169915 0.3065026
#> [2,] -0.2220688 0.2647569
#> [3,] -0.3114831 0.2298145
```
