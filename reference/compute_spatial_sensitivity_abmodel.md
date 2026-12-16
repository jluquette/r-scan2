# Allele balance at the midpoint of every sensitivity window

Estimates the allele balance (AB) Gaussian process at the midpoint of
each window of `grs.for.sens`, in parallel. The result is the AB part of
the covariates used to model spatial somatic sensitivity. Used by the
SCAN2 pipeline's AB model covariate step (`abmodel_covariates.R`).

## Usage

``` r
compute_spatial_sensitivity_abmodel(
  single.cell.id,
  ab.fits,
  integrated.table.path,
  grs.for.sens,
  grs.for.parallelization = analysis_set_tiling_for_parallelization_helper(regions =
    GenomicRanges::reduce(grs.for.sens), total.tiles = 10),
  quiet = TRUE,
  report.mem = TRUE
)
```

## Arguments

- single.cell.id:

  Name of the single cell, as in the integrated table.

- ab.fits:

  AB model parameter fits for the cell (as read by
  [`add_ab_fits()`](https://jluquette.github.io/r-scan2/reference/add_ab_fits.md)).

- integrated.table.path:

  Path to the tabix-indexed integrated table.

- grs.for.sens:

  [GenomicRanges::GRanges](https://rdrr.io/pkg/GenomicRanges/man/GRanges-class.html)
  of windows at which to estimate AB, generated outside this function.
  Must match the windows of the depth covariates.

- grs.for.parallelization:

  [GenomicRanges::GRanges](https://rdrr.io/pkg/GenomicRanges/man/GRanges-class.html)
  of chunks for parallel processing; by default about 10 chunks covering
  `grs.for.sens`.

- quiet:

  If `FALSE`, print progress of training site reading.

- report.mem:

  Passed to
  [`perfcheck()`](https://jluquette.github.io/r-scan2/reference/perfcheck.md).

## Value

A
[data.table::data.table](https://rdrr.io/pkg/data.table/man/data.table.html)
with `chr`, `start` and `end` of each window followed by the AB model
estimates at its midpoint (`gp.mu`, `gp.sd`).

## Details

Windows are processed in chunks of `grs.for.parallelization` with
[`future.apply::future_lapply()`](https://future.apply.futureverse.org/reference/future_lapply.html);
each window is assigned to the chunk its start falls in. For each chunk,
the germline training sites of the single cell are read from the
integrated table and the AB model is evaluated at the window midpoints.
Chunks without training sites are skipped. The function takes plain
arguments rather than a
[SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
object because forked workers would otherwise copy the whole object
(2-2.5 GB for a human genome) into each worker.

Spatial sensitivity applies only to VAF-based calls, not to signature
rescue.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other sensitivity and mutation burden:
[`assess_covariate()`](https://jluquette.github.io/r-scan2/reference/assess_covariate.md),
[`count_germline_sites_for_sens()`](https://jluquette.github.io/r-scan2/reference/count_germline_sites_for_sens.md),
[`estimate_burden_by_spatial_sensitivity()`](https://jluquette.github.io/r-scan2/reference/estimate_burden_by_spatial_sensitivity.md),
[`experimental_mutburden_estimators()`](https://jluquette.github.io/r-scan2/reference/experimental_mutburden_estimators.md),
[`model_somatic_sensitivity()`](https://jluquette.github.io/r-scan2/reference/model_somatic_sensitivity.md),
[`select_muttype_and_alleletype()`](https://jluquette.github.io/r-scan2/reference/select_muttype_and_alleletype.md),
[`sim_negbin_estimator()`](https://jluquette.github.io/r-scan2/reference/sim_negbin_estimator.md),
[`somatic_sensitivity()`](https://jluquette.github.io/r-scan2/reference/somatic_sensitivity.md)

## Examples

``` r
if (FALSE) { # \dontrun{
# Needs an integrated table, AB fits and pipeline-generated windows
load("fits.rda")   # loads `fits`
windows <- genome_string_to_tiling("hs37d5", tilewidth=1000)
ab <- compute_spatial_sensitivity_abmodel(single.cell.id="h25", ab.fits=fits,
    integrated.table.path="integrated_table.tab.gz", genome.string="hs37d5",
    grs.for.sens=windows)
} # }
```
