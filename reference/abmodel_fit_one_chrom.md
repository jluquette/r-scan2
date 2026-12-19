# Fit the allele balance model on one chromosome

Fits the parameters of the Gaussian process that models allele balance
along one chromosome of a single cell, from the phased germline het SNPs
(training sites) in the integrated table. This is the allele balance
model fitting step of the SCAN2 pipeline; the fits of all chromosomes
become the `ab.fits` slot of a
[SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
object.

## Usage

``` r
abmodel_fit_one_chrom(
  path,
  sc.sample,
  chrom,
  genome.seqinfo,
  n.chunks = 1,
  n.logp.samples.per.chunk = 20000,
  hsnp.tilesize = 100,
  n.tiles = 250,
  refine.n.steps = 4,
  refine.top.n = 50,
  hsnp.tile.downsample.seed = 1,
  alim = c(-7, 2),
  blim = c(2, 4),
  clim = c(-7, 2),
  dlim = c(2, 6),
  kernel = "gaussian"
)
```

## Arguments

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

- n.chunks:

  Number of chunks of random parameter sets per step; the chunks run in
  parallel with
  [`future.apply::future_lapply()`](https://future.apply.futureverse.org/reference/future_lapply.html).

- n.logp.samples.per.chunk:

  Number of random parameter sets per chunk.

- hsnp.tilesize:

  Number of consecutive SNPs per tile, and per block of the likelihood
  approximation.

- n.tiles:

  Number of tiles to keep, or `NULL` to use all training SNPs.

- refine.n.steps:

  Number of refinement steps.

- refine.top.n:

  Number of best parameter sets that set the ranges of the next step.

- hsnp.tile.downsample.seed:

  Random seed for choosing tiles.

- alim, blim, clim, dlim:

  Starting ranges of `a` and `c`, and of `log10(b)` and `log10(d)` (b
  and d are in base pairs).

## Value

A list of the settings (`n.chunks`, `n.logp.samples.per.chunk`,
`n.tiles`, `hsnp.tilesize`, `n.steps`, `top.n`), `refine.records` (the
result of
[`abmodel_refine_parameter_space()`](https://jluquette.github.io/r-scan2/reference/abmodel_refine_parameter_space.md)
at each step) and `fit`: a one-row data.frame of the best parameters
`a`, `b`, `c`, `d` and their `logp`. Stops if `chrom` is not in
`genome.seqinfo`.

## Details

The model: at each training SNP the reads on haplotype 1 are binomial
with probability `1/(1 + exp(-B))`, where the latent allele balance `B`
along the chromosome is a Gaussian process with covariance
[`K_func()`](https://jluquette.github.io/r-scan2/reference/K_func.md),
the sum of two squared exponential kernels with parameters `a`, `b`, `c`
and `d`. The parameters are fit by a refined random search: random
parameter sets in the current ranges are scored by an approximate
log-likelihood
([`abmodel_refine_parameter_space()`](https://jluquette.github.io/r-scan2/reference/abmodel_refine_parameter_space.md)),
the ranges are shrunk to those of the best sets, and this is repeated
`refine.n.steps` times. Training SNPs are first downsampled to `n.tiles`
runs of `hsnp.tilesize` consecutive SNPs
([`abmodel_downsample_hsnps()`](https://jluquette.github.io/r-scan2/reference/abmodel_downsample_hsnps.md)),
which cuts runtime more than 10-fold with very similar results.

Only one chromosome is read at a time, which saves memory in genomes
with many SNPs (e.g. crossbred mice).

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
if (nzchar(Sys.which("tabix"))) {
    x <- example_scan2()
    path <- system.file("extdata", "legacy_tiny_integrated_table.tab.gz", package="scan2")
    # Far fewer samples and steps than a real fit, to run quickly
    fit <- abmodel_fit_one_chrom(path, sc.sample="h25", chrom="22",
        genome.seqinfo=x@genome.seqinfo, n.logp.samples.per.chunk=100,
        n.tiles=5, refine.n.steps=2)
    fit$fit
}
#> Importing GATK table..
#> Selecting columns:
#>     (1) chr 
#>     (2) pos 
#>     (3) dbsnp 
#>     (4) refnt 
#>     (5) altnt 
#>     (6) bulk.gt 
#>     (7) bref 
#>     (8) balt 
#>     (9) bulk.dp 
#>     (10) bulk.af 
#>     (11) bulk.binom.prob 
#>     (12) tref 
#>     (13) talt 
#>     (14) tcells 
#>     (15) muttype 
#>     (16) mutsig 
#>     (17) balt.lowmq 
#>     (18) phased.gt 
#>     (19) training.site 
#>     (20) nalleles 
#>     (21) unique.donors 
#>     (22) unique.cells 
#>     (23) unique.bulks 
#>     (24) max.out 
#>     (25) sum.out 
#>     (26) sum.bulk 
#>     (27) somatic.candidate 
#>     (28) resampled.training.site 
#>     (31) h25 [single cell]
#>     (32) ref [single cell]
#>     (33) alt [single cell]
#> Read 2450 lines
#> downsampling 775 hSNPs (8 tiles) to 475 hSNPs (5 tiles)
#> Chrom: 22 refinement step 1 n.chunks 1 
#>     param space: a=(-7.000,2.000), b=(2.000,4.000), c=(-7.000,2.000), d=(2.000,6.000)
#> Chrom: 22 refinement step 2 n.chunks 1 
#>     param space: a=(-6.786,1.867), b=(2.086,3.985), c=(-6.910,1.786), d=(2.747,5.983)
#>            a        b         c        d      logp
#> 69 -2.601127 1391.352 0.7903533 7928.812 -8378.174
```
