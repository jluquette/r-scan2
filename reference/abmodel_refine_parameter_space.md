# One refinement step of the allele balance model fit

Scores random parameter sets drawn from the current ranges
([`abmodel_sample()`](https://jluquette.github.io/r-scan2/reference/abmodel_sample.md))
and returns them with new, narrower ranges spanning the `top.n` best
([`abmodel_shrink_parameter_space()`](https://jluquette.github.io/r-scan2/reference/abmodel_shrink_parameter_space.md)).
Called repeatedly by
[`abmodel_fit_one_chrom()`](https://jluquette.github.io/r-scan2/reference/abmodel_fit_one_chrom.md).

## Usage

``` r
abmodel_refine_parameter_space(
  hsnps,
  n.chunks = 1,
  n.logp.samples.per.chunk = 20000,
  top.n = 50,
  hsnp.tilesize = 100,
  alim = c(-7, 2),
  blim = c(2, 4),
  clim = c(-7, 2),
  dlim = c(2, 6),
  kernel = "gaussian"
)
```

## Arguments

- hsnps:

  A
  [data.table::data.table](https://rdrr.io/pkg/data.table/man/data.table.html)
  of training SNPs on one chromosome, sorted by position, with columns
  `pos`, `phased.hap1` and `phased.hap2`.

- n.chunks:

  Number of chunks of parameter sets.

- n.logp.samples.per.chunk:

  Number of parameter sets per chunk.

- top.n:

  Number of best sets used for the new ranges.

- hsnp.tilesize:

  Number of SNPs per block of the likelihood approximation.

- alim, blim, clim, dlim:

  Current ranges of `a`, `log10(b)`, `c` and `log10(d)`.

## Value

A list with `logp.samples`, a data.frame of all parameter sets (`a`,
`b`, `c`, `d`, `logp`) sorted from best to worst, and `new.param.space`,
a 2-row matrix of new ranges (see
[`abmodel_shrink_parameter_space()`](https://jluquette.github.io/r-scan2/reference/abmodel_shrink_parameter_space.md)).
Prints the current ranges.

## Details

Each of the `n.chunks` chunks of parameter sets is drawn from its own
reproducible random number stream (the streams of
`future.apply::future_lapply(future.seed=0)`, which earlier versions ran
the chunks with), and the log-likelihoods of all sets are computed on
`scan2.threads` threads (else as many as the
[`future::plan()`](https://future.futureverse.org/reference/plan.html)
has workers). The log-likelihood is approximated in blocks of
`hsnp.tilesize` consecutive SNPs (see
[`abmodel_approx_logp()`](https://jluquette.github.io/r-scan2/reference/abmodel_approx_logp.md)).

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
[`abmodel_sample()`](https://jluquette.github.io/r-scan2/reference/abmodel_sample.md),
[`abmodel_shrink_parameter_space()`](https://jluquette.github.io/r-scan2/reference/abmodel_shrink_parameter_space.md),
[`alg3_2_2()`](https://jluquette.github.io/r-scan2/reference/alg3_2_2.md),
[`infer_gp_block()`](https://jluquette.github.io/r-scan2/reference/infer_gp1.md),
[`infer_gp_kalman()`](https://jluquette.github.io/r-scan2/reference/infer_gp_kalman.md)

## Examples

``` r
x <- example_scan2()
hsnps <- x@gatk[training.site == TRUE & muttype == "snv"]
step <- abmodel_refine_parameter_space(hsnps, n.logp.samples.per.chunk=50, top.n=10)
#>     param space: a=(-7.000,2.000), b=(2.000,4.000), c=(-7.000,2.000), d=(2.000,6.000)
head(step$logp.samples, 3)
#>             a        b         c          d      logp
#> 5  -1.8096405 3475.923  1.876593 11249.1974 -13788.87
#> 12  0.2877852 9560.177 -3.413014   156.5757 -13810.14
#> 22  1.3584926 5624.161 -5.035210 27315.6677 -13819.70
step$new.param.space
#>              a        b         c        d
#> [1,] -6.544565 2.194724 -5.035210 3.305111
#> [2,]  1.585345 3.787154  1.933674 5.771356
```
