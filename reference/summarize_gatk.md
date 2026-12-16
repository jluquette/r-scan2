# Summarize one part of a SCAN2 object

The parts of
[`make_summary_scan2()`](https://jluquette.github.io/r-scan2/reference/make_summary_scan2.md):
each function summarizes one part of a
[SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
object into the corresponding slot of the
[summary.SCAN2](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)
object. They are rarely called directly.

## Usage

``` r
filter_gatk_potentially_shared(object, quiet = FALSE)

filter_gatk_and_nearby_hets(object, flank = 2500, quiet = FALSE)

summarize_gatk(object, quiet = FALSE)

summarize_training_data(object, quiet = FALSE)

summarize_ab_fits(object, quiet = FALSE)

summarize_ab_distn(object, quiet = FALSE)

summarize_mut_models(object, quiet = FALSE)

summarize_static_filters(object, quiet = FALSE)

summarize_cigar_data(object, quiet = FALSE)

summarize_fdr_prior_data(object, quiet = FALSE)

summarize_mapd(object, quiet = FALSE)

summarize_binned_counts(object, quiet = FALSE)

summarize_depth_profile(object, quiet = FALSE)

summarize_mutsig_rescue(object, quiet = FALSE)

summarize_spatial_sensitivity(object, quiet = FALSE)
```

## Arguments

- object:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object.

- quiet:

  If `TRUE`, print no progress messages.

- flank:

  Distance in bp around each kept somatic site within which germline
  training sites are kept.

## Value

A list for the summary slot, as described above. Parts of the analysis
that were not run give `NULL` elements, sometimes with a `message`.
`filter_gatk_and_nearby_hets()` and `filter_gatk_potentially_shared()`
return tables compressed with
[`compress_dt()`](https://jluquette.github.io/r-scan2/reference/compress_dt.md).

## Details

|  |  |  |
|----|----|----|
| Function | Summary slot | Contents |
| `summarize_gatk()` | `gatk.info`, `gatk.calls`, `gatk`, `gatk.shared` | `nrows` of the site table; the called, rescued and rescue candidate sites (uncompressed); and the tables from the two filter functions below |
| `filter_gatk_and_nearby_hets()` | `gatk` | all columns for: somatic candidates consistent with the allele balance, and sites with strong bulk support at bulk allele fraction below 0.25 (possible mosaics), that pass the depth, dbSNP, alt read and (for indels) cross-sample filters; germline training sites within `flank` bp of these; and all resampled training sites. Enough to plot the region around each candidate and to rescue by mutation signature |
| `filter_gatk_potentially_shared()` | `gatk.shared` | a few columns for candidate (or bulk-supported) sites with alt reads in more than one cell (`tcells > 1`). Rows are chosen without single cell information, so the tables of different cells can be compared |
| `summarize_training_data()` | `training.data` | numbers of training SNPs and indels (also per phase and resampled), and the approximate allele balance covariance of neighbouring sites |
| `summarize_ab_fits()` | `ab.fits` | the allele balance model parameters |
| `summarize_ab_distn()` | `ab.distn` | [`approxify()`](https://jluquette.github.io/r-scan2/reference/approxify.md)d `af`, `gp.mu` and `gp.sd` at all sites and at training SNPs |
| `summarize_mut_models()` | `mut.models` | [`approxify()`](https://jluquette.github.io/r-scan2/reference/approxify.md)d `abc.pv`, `lysis.pv` and `mda.pv` at training SNPs and indels |
| `summarize_static_filters()` | `static.filters` | filter parameters, and counts of candidates passing the static filters per mutation type |
| `summarize_cigar_data()` | `cigar.data` | the CIGAR score cutoffs from `@excess.cigar.scores` |
| `summarize_fdr_prior_data()` | `fdr.prior.data` | the FDR prior data |
| `summarize_mapd()` | `mapd` | MAPD at several bin sizes and the canonical MAPD, from autosome and sex chromosome bins collapsed 50-fold and GC-corrected |
| `summarize_binned_counts()` | `binned.counts` | single cell and bulk counts collapsed 100-fold, GC-corrected and segmented ([`segment_cbs()`](https://jluquette.github.io/r-scan2/reference/segment_cbs.md), [`mimic_ginkgo()`](https://jluquette.github.io/r-scan2/reference/mimic_ginkgo.md)) |
| `summarize_depth_profile()` | `depth.profile` | compressed depth tables, `clamp.dp` and [`mean_coverage()`](https://jluquette.github.io/r-scan2/reference/mean_coverage.md) |
| `summarize_mutsig_rescue()` | `mutsig.rescue` | `@mutsig.rescue` unchanged |
| `summarize_spatial_sensitivity()` | `spatial.sensitivity` | tile width, model coefficients, burdens and sensitivities; assessments of the models on held-out tiles and of each covariate; and the compressed training sites and 1 kb sensitivity profile ([`compress_spatial_sens()`](https://jluquette.github.io/r-scan2/reference/compress_spatial_sens.md)) |

The "canonical" MAPD is the one closest to the MAPDs SCAN2 used to
report, computed with ~50,000 variable-width bins genome-wide (the "50k"
bins of Baslan et al.).

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other summary objects:
[`approxify()`](https://jluquette.github.io/r-scan2/reference/approxify.md),
[`compress_dt()`](https://jluquette.github.io/r-scan2/reference/compress_dt.md),
[`compress_spatial_sens()`](https://jluquette.github.io/r-scan2/reference/compress_spatial_sens.md),
[`load_summary()`](https://jluquette.github.io/r-scan2/reference/load_summary.md),
[`quantize_raw1()`](https://jluquette.github.io/r-scan2/reference/quantize_raw1.md),
[`summarize_call_mutations_and_mutburden()`](https://jluquette.github.io/r-scan2/reference/summarize_call_mutations_and_mutburden.md),
[`summary,SCAN2-method`](https://jluquette.github.io/r-scan2/reference/make_summary_scan2.md),
[`summary.SCAN2-class`](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)

## Examples

``` r
x <- example_scan2()
g <- summarize_gatk(x, quiet=TRUE)
g$gatk.info
#> $nrows
#> [1] 2450
#> 
dim(decompress_dt(g$filtered.gatk))
#> [1] 164  82
summarize_static_filters(x, quiet=TRUE)$snv
#> 
#> FALSE  TRUE  <NA> 
#>    15     2     0 
summarize_ab_fits(x, quiet=TRUE)$params
#>            a        b        c        d     logp
#> 22 -1.783158 1603.077 1.113702 12037.48 -13769.9
suppressWarnings(summarize_mapd(x, quiet=TRUE))$canonical.mapd
#> [1] 0.7125224
```
