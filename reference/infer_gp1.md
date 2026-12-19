# Estimate allele balance at candidate sites

Estimates the local allele balance at each site from the nearby training
SNPs and the fitted allele balance model. `infer_gp1()` is the form used
by the SCAN2 pipeline (through
[`compute_ab_given_sites_and_training_data()`](https://jluquette.github.io/r-scan2/reference/compute_ab_given_sites_and_training_data.md)).
`infer_gp()` is an older form that processes sites in chunks;
`infer_gp_block()` estimates one site.

## Usage

``` r
infer_gp_block(
  ssnvs,
  fit,
  hsnps,
  ctx,
  flank = 1e+05,
  max.hsnps = 150,
  verbose = FALSE
)

infer_gp(
  ssnvs,
  fit,
  hsnps,
  chunk = 2500,
  flank = 1e+05,
  max.hsnps = 150,
  verbose = FALSE,
  spikein = FALSE
)

infer_gp1(
  ssnvs,
  fit,
  hsnps,
  flank = 1e+05,
  max.hsnps = 150,
  verbose = FALSE,
  n.threads = getOption("scan2.threads", 1L)
)
```

## Arguments

- ssnvs:

  A data.frame of sites on one chromosome with a column `pos`.

- fit:

  The model parameters for that chromosome: a one-row data.frame with
  columns `a`, `b`, `c` and `d`, e.g. a row of the `ab.fits` slot of a
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object.

- hsnps:

  Training SNPs on the same chromosome, sorted by position, with columns
  `pos`, `phased.hap1` and `phased.hap2`.

- ctx:

  Working memory from
  [`abmodel_approx_ctx()`](https://jluquette.github.io/r-scan2/reference/abmodel_approx_logp.md)
  with `hsnp.chunksize` at least `2*max.hsnps + 1`.

- flank:

  Maximum distance of the training SNPs used, in base pairs.

- max.hsnps:

  Maximum number of training SNPs used on each side.

- verbose:

  If `TRUE`, report progress (`infer_gp()` only).

- chunk:

  Number of sites per chunk.

- spikein:

  If `TRUE`, leave out sites that are training SNPs.

- n.threads:

  Number of threads `infer_gp1()` uses (default: option `scan2.threads`,
  else 1). Results do not depend on it. Keep BLAS single-threaded (e.g.
  `OPENBLAS_NUM_THREADS=1`) when using several.

## Value

The mean `gp.mu` and standard deviation `gp.sd` of the latent allele
balance at each site, on the logit scale: the allele balance is
`1/(1 + exp(-gp.mu))`. `infer_gp1()` returns a matrix with one row per
site; `infer_gp()` and `infer_gp_block()` return a data.frame.

## Details

For each site, the training SNPs within `flank` bases, at most
`max.hsnps` on each side, are used: the Laplace approximation is fitted
to them
([`abmodel_approx_logp()`](https://jluquette.github.io/r-scan2/reference/abmodel_approx_logp.md))
and the allele balance predicted at the site
([`alg3_2_2()`](https://jluquette.github.io/r-scan2/reference/alg3_2_2.md)).
SNPs farther away carry essentially no information after whole-genome
amplification, and small windows keep the matrix operations fast.

A site that is itself a training SNP is estimated with that SNP left out
(leave-one-out), so that germline SNPs can be scored like somatic
candidates, e.g. to estimate sensitivity. `infer_gp1()` always does
this; `infer_gp()` only with `spikein=TRUE`, which needs `chunk=1`.
`infer_gp_block()` is only guaranteed to be correct for a single site.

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
[`infer_gp_kalman()`](https://jluquette.github.io/r-scan2/reference/infer_gp_kalman.md)

## Examples

``` r
x <- example_scan2()
hsnps <- x@gatk[training.site == TRUE & muttype == "snv"]
sites <- x@gatk[somatic.candidate == TRUE & muttype == "snv"][1:3, .(chr, pos)]
infer_gp1(sites, fit=x@ab.fits, hsnps=hsnps)
#>           gp.mu    gp.sd
#> [1,]  0.1745293 1.230294
#> [2,]  0.1744046 1.230497
#> [3,] -0.1408749 1.515486
infer_gp(sites, fit=x@ab.fits, hsnps=hsnps, chunk=1)
#>        gp.mu    gp.sd
#> 1  0.1745293 1.230294
#> 2  0.1744046 1.230497
#> 3 -0.1408749 1.515486
infer_gp_block(sites[1], fit=x@ab.fits, hsnps=hsnps,
    ctx=abmodel_approx_ctx(c(), c(), c(), hsnp.chunksize=310))
#>       gp.mu    gp.sd
#> 1 0.1745293 1.230294
# A training SNP is estimated without itself
infer_gp1(hsnps[100], fit=x@ab.fits, hsnps=hsnps)
#>          gp.mu     gp.sd
#> [1,] -1.271033 0.2755427
```
