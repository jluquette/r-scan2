# Run the SCAN2 analysis of one single cell

Runs every step of the SCAN2 analysis of a single cell on the integrated
table and the precomputed inputs, and returns the analyzed
[SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
object with mutation calls, burden and sensitivity. This is the main
step of the SCAN2 pipeline (`call_mutations.R`);
[`testpipe()`](https://jluquette.github.io/r-scan2/reference/testpipe.md)
runs it on test data.

## Usage

``` r
run_chunked_pipeline(
  object,
  int.tab,
  abfits,
  sccigars,
  bulkcigars,
  trainingcigars,
  ab.ests.and.models.path = NULL,
  excess.cigar.scores.path = NULL,
  what.to.compute = c("ab.ests.and.models", "excess.cigar"),
  grs.for.parallelization = analysis_set_tiling_for_parallelization(object),
  report.mem = TRUE,
  verbose = TRUE
)

run_pipeline(
  object,
  int.tab,
  abfits,
  sccigars,
  bulkcigars,
  trainingcigars,
  dptab,
  sc.binned.counts,
  bulk.binned.counts,
  gc.content.bins,
  ab.ests.and.models.path = NULL,
  excess.cigar.scores.path = NULL,
  abmodel.covs,
  depth.covs,
  grs.for.parallelization = analysis_set_tiling_for_parallelization(object),
  report.mem = TRUE,
  verbose = TRUE
)
```

## Arguments

- object:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object for one single cell, from
  [`make_scan()`](https://jluquette.github.io/r-scan2/reference/make_scan.md).

- int.tab:

  Path to the tabix-indexed integrated table, from
  [`make_integrated_table()`](https://jluquette.github.io/r-scan2/reference/make_integrated_table.md)
  and
  [`write_integrated_table()`](https://jluquette.github.io/r-scan2/reference/write_integrated_table.md).

- abfits:

  Path to the AB model parameter fits (`.rda`) of the cell.

- sccigars, bulkcigars:

  Paths to the CIGAR operation count tables of the single cell and the
  bulk at candidate sites.

- trainingcigars:

  Path to the CIGAR counts at germline training sites, the null
  distribution for excess CIGAR scores.

- ab.ests.and.models.path:

  Optional path to a tabix-indexed file of precomputed AB estimates and
  mutation models, read instead of computed.

- excess.cigar.scores.path:

  Optional path to a tabix-indexed file of precomputed excess CIGAR
  scores.

- what.to.compute:

  Which per-chunk parts to compute or read: `"ab.ests.and.models"`
  and/or `"excess.cigar"`.

- grs.for.parallelization:

  [GenomicRanges::GRanges](https://rdrr.io/pkg/GenomicRanges/man/GRanges-class.html)
  of non-overlapping tiles, with sequence lengths: the sites analyzed,
  and the ranges that decide which training hSNPs each site's AB
  estimate uses.

- report.mem:

  Passed to
  [`perfcheck()`](https://jluquette.github.io/r-scan2/reference/perfcheck.md).

- verbose:

  If `TRUE`, print the messages of each step.

- dptab:

  Path to the depth profile (`.rda`) from
  [`digest_depth_profile()`](https://jluquette.github.io/r-scan2/reference/digest_depth_profile.md).

- sc.binned.counts, bulk.binned.counts, gc.content.bins:

  Paths to the binned read counts of the cell and the bulk and the GC
  content of the bins (see
  [`read_binned_counts()`](https://jluquette.github.io/r-scan2/reference/read_binned_counts.md)).

- abmodel.covs, depth.covs:

  Paths to the AB model and depth covariate tables of the sensitivity
  windows (see
  [`add_sensitivity_covariates()`](https://jluquette.github.io/r-scan2/reference/add_sensitivity_covariates.md)).

## Value

The analyzed
[SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
object. `run_chunked_pipeline()` returns the object after the per-chunk
steps only.

## Details

`run_chunked_pipeline()` does the per-site steps on the sites of the
tiles in `grs.for.parallelization`: it makes one SCAN2 object holding
every tile's sites, reads the integrated table
([`read_integrated_table()`](https://jluquette.github.io/r-scan2/reference/read_integrated_table.md))
and, depending on `what.to.compute`, computes AB estimates and mutation
models
([`add_ab_fits()`](https://jluquette.github.io/r-scan2/reference/add_ab_fits.md),
[`compute_ab_estimates()`](https://jluquette.github.io/r-scan2/reference/compute_ab_estimates.md),
[`compute_models()`](https://jluquette.github.io/r-scan2/reference/compute_models.md))
and excess CIGAR scores
([`add_cigar_data()`](https://jluquette.github.io/r-scan2/reference/add_cigar_data.md),
[`compute_excess_cigar_scores()`](https://jluquette.github.io/r-scan2/reference/compute_excess_cigar_scores.md)).
Results are identical to running one object per tile and joining them
with
[`concat()`](https://jluquette.github.io/r-scan2/reference/concat.md),
as earlier versions did: each tile's sites get AB estimates from the
training hSNPs near that tile only. The work is parallelized with
threads, not with `future` workers: option `scan2.threads` if set, else
as many threads as the current
[`future::plan()`](https://future.futureverse.org/reference/plan.html)
has workers. If a precomputed path is given, that part is read from file
instead of computed. A component left out of `what.to.compute` is
neither computed nor read, so its columns are missing.

`run_pipeline()` runs `run_chunked_pipeline()` with both components,
then on the whole object:
[`compute_static_filters()`](https://jluquette.github.io/r-scan2/reference/compute_static_filters.md),
[`compute_fdr_prior_data()`](https://jluquette.github.io/r-scan2/reference/compute_fdr_prior_data.md),
[`compute_fdr()`](https://jluquette.github.io/r-scan2/reference/compute_fdr.md),
[`call_mutations()`](https://jluquette.github.io/r-scan2/reference/call_mutations.md)
at the config's `target_fdr`,
[`add_depth_profile()`](https://jluquette.github.io/r-scan2/reference/add_depth_profile.md),
[`add_binned_counts()`](https://jluquette.github.io/r-scan2/reference/add_binned_counts.md),
[`compute_mutburden()`](https://jluquette.github.io/r-scan2/reference/compute_mutburden.md),
[`add_sensitivity_covariates()`](https://jluquette.github.io/r-scan2/reference/add_sensitivity_covariates.md)
and
[`compute_sensitivity_models()`](https://jluquette.github.io/r-scan2/reference/compute_sensitivity_models.md).
If the config sets `mimic_legacy`, the steps use legacy mode and the
random number generator is set back to Mersenne-Twister after the
parallel step, to reproduce very old SCAN2 results. Each step's time and
memory are printed with
[`perfcheck()`](https://jluquette.github.io/r-scan2/reference/perfcheck.md).

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other pipeline entry points:
[`combine_permutations()`](https://jluquette.github.io/r-scan2/reference/combine_permutations.md),
[`digest_depth_profile()`](https://jluquette.github.io/r-scan2/reference/digest_depth_profile.md),
[`join_phased_hsnps()`](https://jluquette.github.io/r-scan2/reference/join_phased_hsnps.md),
[`make_callable_regions()`](https://jluquette.github.io/r-scan2/reference/make_callable_regions.md),
[`make_integrated_table()`](https://jluquette.github.io/r-scan2/reference/make_integrated_table.md),
[`make_permuted_mutations()`](https://jluquette.github.io/r-scan2/reference/make_permuted_mutations.md),
[`mutsig_rescue()`](https://jluquette.github.io/r-scan2/reference/mutsig_rescue.md),
[`perfcheck()`](https://jluquette.github.io/r-scan2/reference/perfcheck.md),
[`single_thread_blas()`](https://jluquette.github.io/r-scan2/reference/single_thread_blas.md)

## Examples

``` r
if (FALSE) { # \dontrun{
# Takes about 40 s; testpipe() runs the same on any shipped test set
f <- function(name) system.file("extdata", paste0("legacy_tiny_", name), package="scan2")
x <- make_scan(single.cell="h25", config.path=f("config.yaml"))
x <- run_pipeline(x, int.tab=f("integrated_table.tab.gz"), abfits=f("fits.rda"),
    sccigars=f("sc_combined_4_files_cigars.tab.gz"),
    bulkcigars=f("bulk_combined_4_files_cigars.tab.gz"),
    trainingcigars=f("cigardata.tab.gz"), dptab=f("sc_dptab.rda"),
    sc.binned.counts=f("sc_binned_counts.tab.gz"),
    bulk.binned.counts=f("bulk_binned_counts.tab.gz"),
    gc.content.bins=f("gc_content_bins.tab.gz"),
    abmodel.covs=f("abmodel_covariates.tab.gz"),
    depth.covs=f("depth_covariates.tab.gz"),
    grs.for.parallelization=analysis_set_tiling_for_parallelization(x, n.cores=1))
} # }
```
