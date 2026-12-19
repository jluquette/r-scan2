# Downsample training SNPs to random tiles

Splits the training SNPs, in order, into tiles of `hsnp.tilesize`
consecutive SNPs and keeps `n.tiles` tiles chosen at random. Used by
[`abmodel_fit_one_chrom()`](https://jluquette.github.io/r-scan2/reference/abmodel_fit_one_chrom.md)
to make fitting faster while keeping runs of neighboring SNPs, which
carry the information on correlation.

## Usage

``` r
abmodel_downsample_hsnps(
  hsnps,
  hsnp.tilesize = 100,
  n.tiles = 250,
  seed = 1,
  verbose = TRUE
)
```

## Arguments

- hsnps:

  A
  [data.table::data.table](https://rdrr.io/pkg/data.table/man/data.table.html)
  of training SNPs, sorted by position.

- hsnp.tilesize:

  Number of SNPs per tile. The last tile may be shorter.

- n.tiles:

  Number of tiles to keep; all if there are fewer. `NULL` skips
  downsampling.

- seed:

  Random seed, for reproducible results.

- verbose:

  If `TRUE`, print the numbers of SNPs and tiles before and after.

## Value

The kept rows of `hsnps`, in order, with a column `tile.id` added.
`hsnps` unchanged if `n.tiles` is `NULL`.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other allele balance model: gaussian process fitting:
[`K_func()`](https://jluquette.github.io/r-scan2/reference/K_func.md),
[`abmodel_approx_ctx()`](https://jluquette.github.io/r-scan2/reference/abmodel_approx_logp.md),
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
kept <- abmodel_downsample_hsnps(hsnps, hsnp.tilesize=100, n.tiles=3)
#> downsampling 775 hSNPs (8 tiles) to 275 hSNPs (3 tiles)
table(kept$tile.id)
#> 
#>   1   4   8 
#> 100 100  75 
```
