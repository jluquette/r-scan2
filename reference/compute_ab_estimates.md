# Estimate the local allele balance at every site

Uses the fitted allele balance (AB) model to estimate, at every site in
the `@gatk` table, the expected fraction of reads from each haplotype
given the nearby germline heterozygous SNPs (training hSNPs). True
somatic mutations should have an alt allele fraction consistent with
this local allele balance;
[`compute_models()`](https://jluquette.github.io/r-scan2/reference/compute_models.md)
tests that.

## Usage

``` r
compute_ab_estimates(object, path = NULL, quiet = FALSE, tiles = NULL)

# S4 method for class 'SCAN2'
compute_ab_estimates(object, path = NULL, quiet = FALSE, tiles = NULL)
```

## Arguments

- object:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object with `@gatk` and `@ab.fits` filled
  ([`read_integrated_table()`](https://jluquette.github.io/r-scan2/reference/read_integrated_table.md),
  [`add_ab_fits()`](https://jluquette.github.io/r-scan2/reference/add_ab_fits.md)).

- path:

  Optional path to a bgzipped, tabix-indexed table of precomputed
  estimates with columns `chr`, `pos`, `refnt`, `altnt`, `gp.mu` and
  `gp.sd`. `NULL` to compute them.

- quiet:

  If `TRUE`, print no progress messages.

- tiles:

  Optional
  [GenomicRanges::GRanges](https://rdrr.io/pkg/GenomicRanges/man/GRanges-class.html)
  of non-overlapping tiles with sequence lengths, e.g. from
  [`analysis_set_tiling_for_parallelization()`](https://jluquette.github.io/r-scan2/reference/analysis_set_tiling_for_parallelization.md),
  to estimate an object covering many tiles as the tiles would be
  estimated one by one. Ignored when `path` is given.

## Value

`object` with the columns added to `@gatk` (by reference) and
`@ab.estimates` set to a data frame with the number of sites. An error
if a required slot is empty, fewer than 2 training hSNPs are found near
a chunk with sites, or the file at `path` does not match.

## Details

Estimates are made at all sites, not only somatic candidates. The
estimate at a site uses training hSNPs up to 100 kb away, so for a
chunked object (non-`NULL` `@region`) the training hSNPs are read again
from `@integrated.table.path` with flanking regions, widened up to 100
Mb until at least 2 are found. For an object without a region, the
training sites already in `@gatk` are used.

With `tiles`, the sites in `@gatk` are estimated tile by tile as if each
tile were a chunked object, but each chromosome's training hSNPs are
read only once: every tile gets the same hSNPs its own read would give,
so the estimates equal those of separate chunked objects. `@gatk` must
then be sorted by chromosome and position, with every site in one tile.

If `path` is given, precomputed estimates are read from it instead and
must match the `@gatk` table row for row.

Three columns are added to `@gatk`: `gp.mu`, the Gaussian process mean
on the logit scale (the sign says which haplotype is favoured); `gp.sd`,
its standard deviation; and `ab = 1/(1 + exp(-gp.mu))`, the allele
balance as a fraction in \[0, 1\].

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other scan2 objects: building and pipeline steps:
[`SCAN2-class`](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md),
[`add_ab_fits()`](https://jluquette.github.io/r-scan2/reference/add_ab_fits.md),
[`add_binned_counts()`](https://jluquette.github.io/r-scan2/reference/add_binned_counts.md),
[`add_cigar_data()`](https://jluquette.github.io/r-scan2/reference/add_cigar_data.md),
[`add_depth_profile()`](https://jluquette.github.io/r-scan2/reference/add_depth_profile.md),
[`add_sensitivity_covariates()`](https://jluquette.github.io/r-scan2/reference/add_sensitivity_covariates.md),
[`call_mutations()`](https://jluquette.github.io/r-scan2/reference/call_mutations.md),
[`compute_ab_fits()`](https://jluquette.github.io/r-scan2/reference/compute_ab_fits.md),
[`compute_excess_cigar_scores()`](https://jluquette.github.io/r-scan2/reference/compute_excess_cigar_scores.md),
[`compute_fdr()`](https://jluquette.github.io/r-scan2/reference/compute_fdr.md),
[`compute_fdr_prior_data()`](https://jluquette.github.io/r-scan2/reference/compute_fdr_prior_data.md),
[`compute_models()`](https://jluquette.github.io/r-scan2/reference/compute_models.md),
[`compute_mutburden()`](https://jluquette.github.io/r-scan2/reference/compute_mutburden.md),
[`compute_sensitivity_models()`](https://jluquette.github.io/r-scan2/reference/compute_sensitivity_models.md),
[`compute_static_filters()`](https://jluquette.github.io/r-scan2/reference/compute_static_filters.md),
[`concat()`](https://jluquette.github.io/r-scan2/reference/concat.md),
[`get_rscan2_version()`](https://jluquette.github.io/r-scan2/reference/get_rscan2_version.md),
[`make_scan()`](https://jluquette.github.io/r-scan2/reference/make_scan.md),
[`parse_static_filter_params()`](https://jluquette.github.io/r-scan2/reference/parse_static_filter_params.md),
[`read_and_annotate_integrated_table()`](https://jluquette.github.io/r-scan2/reference/read_and_annotate_integrated_table.md),
[`read_config()`](https://jluquette.github.io/r-scan2/reference/read_config.md),
[`read_integrated_table()`](https://jluquette.github.io/r-scan2/reference/read_integrated_table.md),
[`update_static_filter_params()`](https://jluquette.github.io/r-scan2/reference/update_static_filter_params.md)

## Examples

``` r
x <- make_scan(config.path=system.file("extdata", "legacy_tiny_config.yaml", package="scan2"),
    single.cell="h25", region=GenomicRanges::GRanges("22:30000000-30199999"))
x <- read_integrated_table(x, quiet=TRUE,
    path=system.file("extdata", "legacy_tiny_production_integrated_table.tab.gz",
        package="scan2"))
x <- add_ab_fits(x, path=system.file("extdata", "legacy_tiny_fits.rda", package="scan2"))
x <- compute_ab_estimates(x, quiet=TRUE)
x@gatk[1:5, .(chr, pos, af, ab, gp.mu, gp.sd)]
#>       chr      pos        af        ab      gp.mu     gp.sd
#>    <char>    <int>     <num>     <num>      <num>     <num>
#> 1:     22 30001447 0.5000000 0.4297295 -0.2829549 0.4121213
#> 2:     22 30002130 0.5000000 0.4262859 -0.2970211 0.2386562
#> 3:     22 30002440 0.3333333 0.4725758 -0.1098071 0.2517375
#> 4:     22 30002602 0.5416667 0.4255659 -0.2999657 0.2238206
#> 5:     22 30002603 0.4583333 0.4118976 -0.3561262 0.2670774
```
