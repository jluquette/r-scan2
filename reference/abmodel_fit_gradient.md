# Fit the allele balance model by gradient descent

Fits the allele balance model's parameters `a`, `b`, `c`, `d` by
maximizing the Laplace approximation of its log-likelihood with analytic
(tiles) or exact finite-difference (Kalman) gradients. Each of `n.runs`
runs scores `n.random` random parameter sets drawn from the grid
search's starting ranges, then runs a BFGS from the `n.best` best of
them; the best result of all runs is kept. Parameters are bounded to
`a`, `c` in \[-8, 3\], `b` in \[10 bp, 100 kb\] and `d` in \[10 bp, 10
Mb\].

## Usage

``` r
abmodel_fit_gradient(
  hsnps,
  likelihood = c("kalman", "tiles"),
  kernel = "matern52",
  search = c("thorough", "fast"),
  n.random = NULL,
  n.best = NULL,
  n.runs = NULL,
  seed = 1,
  n.threads = scan2_threads(),
  maxit = 200L
)

abmodel_fit_one_chrom_gradient(
  path,
  sc.sample,
  chrom,
  genome.seqinfo,
  likelihood = c("kalman", "tiles"),
  kernel = "matern52",
  hsnp.tilesize = 100,
  n.tiles = 250,
  hsnp.tile.downsample.seed = 1,
  search = c("thorough", "fast"),
  n.random = NULL,
  n.best = NULL,
  n.runs = NULL,
  seed = 1,
  n.threads = scan2_threads()
)
```

## Arguments

- hsnps:

  Training SNPs sorted by position with columns `pos`, `phased.hap1`,
  `phased.hap2`, and `tile.id` for the tiles likelihood (as
  [`abmodel_downsample_hsnps()`](https://jluquette.github.io/r-scan2/reference/abmodel_downsample_hsnps.md)
  gives).

- likelihood:

  `"kalman"` or `"tiles"`.

- kernel:

  One of
  [`abmodel_kernels()`](https://jluquette.github.io/r-scan2/reference/abmodel_kernels.md).

- search:

  How widely each run searches for starting points with the Kalman
  likelihood: `"thorough"` or `"fast"` (see Details). Ignored with the
  tiles likelihood, and for each of `n.random`, `n.best`, `n.runs` that
  is given.

- n.random, n.best:

  Random parameter sets per run, and BFGS starts per run. `NULL`: from
  `search` (256 and 5 thorough, 64 and 3 fast; 256 and 5 for tiles).

- n.runs:

  Number of runs. `NULL`: from `search` (2 thorough, 3 fast; 3 for
  tiles).

- seed:

  Random seed of the first run (run `i` uses `seed + i - 1`); the global
  random number generator is not changed.

- n.threads:

  Number of threads.

- maxit:

  Maximum BFGS iterations per start.

- path:

  Path to the integrated table.

- sc.sample:

  Name of the single cell.

- chrom:

  Chromosome to fit.

- genome.seqinfo:

  The genome's
  [GenomeInfoDb::Seqinfo](https://rdrr.io/pkg/Seqinfo/man/Seqinfo-class.html),
  which must contain `chrom`.

- hsnp.tilesize:

  Number of consecutive SNPs per tile, and per block of the likelihood
  approximation.

- n.tiles:

  Number of tiles to keep, or `NULL` to use all training SNPs.

- hsnp.tile.downsample.seed:

  Random seed for choosing tiles.

## Value

A list: `fit`, a one-row data.frame of `a`, `b`, `c`, `d`, `logp` (the
log-likelihood with Newton from zero, as the grid search computes it),
`kernel`, `likelihood` and `method` (`"gradient_descent"`); `starts`,
one row per BFGS start (run, screen rank, parameters, logp); and
`evaluations`, the number of likelihood evaluations.

## Details

`abmodel_fit_gradient()` fits given training SNPs;
`abmodel_fit_one_chrom_gradient()` reads one chromosome's training SNPs
from the integrated table first (and, for the tiles likelihood,
downsamples them to tiles as the grid fit does).

With the tiles likelihood and the Gaussian kernel the objective is the
grid search's. In tests, 3 runs of 256 random sets and BFGS from the
best 5 reached the best known optimum on every chromosome, more often
than the grid search.

With the Kalman likelihood, `search` sets how widely each run searches
for starting points. `"thorough"` (the default): 2 runs of 256 random
sets and BFGS from the best 5; in tests no single run missed the best
known optimum. `"fast"`: 3 runs of 64 and the best 3; about 28% less CPU
time per chromosome (a run takes 15 s against 31 s on an average
chromosome), with about 1 chromosome in 300 left below the best optimum
in tests. The tiles likelihood always uses 3 runs of 256 and the best 5.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other allele balance model: gaussian process fitting:
[`K_func()`](https://jluquette.github.io/r-scan2/reference/K_func.md),
[`abmodel_approx_ctx()`](https://jluquette.github.io/r-scan2/reference/abmodel_approx_logp.md),
[`abmodel_downsample_hsnps()`](https://jluquette.github.io/r-scan2/reference/abmodel_downsample_hsnps.md),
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
abmodel_fit_gradient(hsnps, likelihood="kalman", kernel="matern52",
    n.random=16, n.best=1, n.runs=1)$fit
#>           a       b        c        d      logp   kernel likelihood
#> 1 -2.436752 648.039 1.176694 10066.38 -13756.73 matern52     kalman
#>             method
#> 1 gradient_descent
```
