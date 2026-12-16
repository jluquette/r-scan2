# FDR of each site, as in legacy SCAN2

For each site, the lowest FDR at which it would be called under each
artifact model, as computed by the original SCAN2. Used by
[`compute_fdr()`](https://jluquette.github.io/r-scan2/reference/compute_fdr.md)
in legacy mode.

## Usage

``` r
compute_fdr_legacy(altreads, dp, gp.mu, gp.sd, nt, na, verbose = TRUE)
```

## Arguments

- altreads, dp:

  Alt read count and depth at each site.

- gp.mu, gp.sd:

  Allele balance estimate at each site (see
  [`infer_gp1()`](https://jluquette.github.io/r-scan2/reference/infer_gp1.md)),
  with `gp.mu` matched to the site's VAF (negative if the VAF is below
  0.5).

- nt, na:

  Expected numbers of true mutations and artifacts at each site (see
  [`estimate_fdr_priors()`](https://jluquette.github.io/r-scan2/reference/estimate_fdr_priors.md)).

- verbose:

  If `TRUE`, show a progress bar.

## Value

A list with numeric vectors `lysis.fdr` and `mda.fdr`, one value per
site (empty if there are no sites).

## Details

For each site the model tables
([`mut_model_tables()`](https://jluquette.github.io/r-scan2/reference/mut_model_tables.md))
are computed and the read counts are ordered from least to most probable
under the artifact model. Each cut-off along that order is a calling
threshold, with alpha the cumulative artifact probability and beta the
cumulative mutation probability;
[`min_fdr()`](https://jluquette.github.io/r-scan2/reference/min_fdr.md)
gives the lowest FDR among thresholds that call the site. This needs the
full tables, so it is slower than the current method. Unlike the
original code, the alpha and beta at the minimum are not returned. Sites
run in parallel with
[`future.apply::future_mapply()`](https://future.apply.futureverse.org/reference/future_mapply.html).

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other mutation models and fdr:
[`bin_afs()`](https://jluquette.github.io/r-scan2/reference/bin_afs.md),
[`compute_fdr_prior_data_for_candidates()`](https://jluquette.github.io/r-scan2/reference/compute_fdr_prior_data_for_candidates.md),
[`compute_pvs_and_betas()`](https://jluquette.github.io/r-scan2/reference/compute_pvs_and_betas.md),
[`dreads()`](https://jluquette.github.io/r-scan2/reference/dreads.md),
[`estimate_fdr_priors()`](https://jluquette.github.io/r-scan2/reference/estimate_fdr_priors.md),
[`estimate_somatic_burden()`](https://jluquette.github.io/r-scan2/reference/estimate_somatic_burden.md),
[`fcontrol()`](https://jluquette.github.io/r-scan2/reference/fcontrol.md),
[`make_nt_tab()`](https://jluquette.github.io/r-scan2/reference/make_nt_tab.md),
[`min_fdr()`](https://jluquette.github.io/r-scan2/reference/min_fdr.md),
[`mut_model_tables()`](https://jluquette.github.io/r-scan2/reference/mut_model_tables.md)

## Examples

``` r
x <- example_scan2()
cand <- x@gatk[somatic.candidate == TRUE & muttype == "snv"][1:3]
# Match the sign of gp.mu to the VAF, as the pipeline does
gp.mu <- ifelse(cand$af < 0.5, -abs(cand$gp.mu), abs(cand$gp.mu))
compute_fdr_legacy(cand$scalt, cand$dp, gp.mu, cand$gp.sd, cand$nt, cand$na,
    verbose=FALSE)
#> $lysis.fdr
#> [1] 0.95 0.95 0.95
#> 
#> $mda.fdr
#> [1] 0.8892356 0.8892366 0.9062629
#> 
cand[, .(lysis.fdr, mda.fdr)]
#>    lysis.fdr   mda.fdr
#>        <num>     <num>
#> 1:      0.95 0.8892356
#> 2:      0.95 0.8892366
#> 3:      0.95 0.9062629
```
