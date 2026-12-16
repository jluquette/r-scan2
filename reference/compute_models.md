# Test every site against the mutation and artifact models

Compares the single cell's alt read count at every site with what a true
mutation and two kinds of amplification artifact would produce, given
the local allele balance from
[`compute_ab_estimates()`](https://jluquette.github.io/r-scan2/reference/compute_ab_estimates.md).
The p-values and powers are used by
[`compute_static_filters()`](https://jluquette.github.io/r-scan2/reference/compute_static_filters.md)
and
[`compute_fdr()`](https://jluquette.github.io/r-scan2/reference/compute_fdr.md).

## Usage

``` r
compute_models(object, path = NULL, verbose = TRUE)

# S4 method for class 'SCAN2'
compute_models(object, path = NULL, verbose = TRUE)
```

## Arguments

- object:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object with allele balance estimates
  ([`compute_ab_estimates()`](https://jluquette.github.io/r-scan2/reference/compute_ab_estimates.md)).

- path:

  Optional path to a bgzipped, tabix-indexed table of precomputed values
  with columns `chr`, `pos`, `refnt`, `altnt` and the five columns
  above. `NULL` to compute them.

- verbose:

  If `TRUE`, show a progress bar.

## Value

`object` with the five columns added to `@gatk` (by reference) and
`@mut.models` set to a data frame with the number of sites. An error if
a required slot is empty or the file at `path` does not match.

## Details

At each site the AB estimate is first matched to the site: `gp.mu` is
given the sign of the haplotype that the site's allele fraction is
closer to (negative if `af < 0.5`).
[`compute_pvs_and_betas()`](https://jluquette.github.io/r-scan2/reference/compute_pvs_and_betas.md)
then computes, from the read count distributions under each model:

|  |  |
|----|----|
| Column | Meaning |
| `abc.pv` | p-value of the alt read count under the true mutation model (allele balance consistency); low values mean the site does not look like a mutation on one haplotype |
| `lysis.pv` | p-value under the model of an artifact arising before amplification (e.g. at cell lysis) |
| `lysis.beta` | probability that a true mutation would be at least as extreme under the lysis model (power) |
| `mda.pv`, `mda.beta` | the same for an artifact arising during amplification |

"At least as extreme" means at most as probable, because the
distributions are not unimodal. If `path` is given, precomputed values
are read from it instead and must match the `@gatk` table row for row.

This is the slowest per-site step: a few milliseconds per site.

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
[`compute_ab_estimates()`](https://jluquette.github.io/r-scan2/reference/compute_ab_estimates.md),
[`compute_ab_fits()`](https://jluquette.github.io/r-scan2/reference/compute_ab_fits.md),
[`compute_excess_cigar_scores()`](https://jluquette.github.io/r-scan2/reference/compute_excess_cigar_scores.md),
[`compute_fdr()`](https://jluquette.github.io/r-scan2/reference/compute_fdr.md),
[`compute_fdr_prior_data()`](https://jluquette.github.io/r-scan2/reference/compute_fdr_prior_data.md),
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
x <- compute_models(x, verbose=FALSE)
x@gatk[1:5, .(chr, pos, scalt, dp, abc.pv, lysis.pv, mda.pv)]
#>       chr      pos scalt    dp    abc.pv    lysis.pv       mda.pv
#>    <char>    <int> <int> <int>     <num>       <num>        <num>
#> 1:     22 30001447    12    24 0.6623730 0.025014646 5.189247e-05
#> 2:     22 30002130    10    20 0.5555908 0.029795307 1.227880e-04
#> 3:     22 30002440     9    27 0.2585194 0.407999778 5.632609e-03
#> 4:     22 30002602    13    24 0.8566882 0.007819557 4.673998e-06
#> 5:     22 30002603    11    24 0.7291262 0.062010972 1.992999e-04
```
