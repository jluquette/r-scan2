# Fit the allele balance model

Fits the parameters of the allele balance (AB) Gaussian process model
for each chromosome from the germline heterozygous SNPs (training hSNPs)
of the single cell. The best fit per chromosome is what
[`add_ab_fits()`](https://jluquette.github.io/r-scan2/reference/add_ab_fits.md)
loads.

## Usage

``` r
compute_ab_fits(
  object,
  path,
  chroms,
  n.cores = parallelly::availableCores(),
  logp.samples.per.step = 20000,
  refine.n.steps = 4,
  refine.top.n = 50,
  n.tiles = 250,
  hsnp.tilesize = 100,
  alim = c(-7, 2),
  blim = c(2, 4),
  clim = c(-7, 2),
  dlim = c(2, 6),
  mode = "modern",
  method = NULL,
  likelihood = NULL,
  kernel = NULL,
  gradient.search = c("thorough", "fast"),
  gradient.runs = NULL
)

# S4 method for class 'SCAN2'
compute_ab_fits(
  object,
  path,
  chroms,
  n.cores = parallelly::availableCores(),
  logp.samples.per.step = 20000,
  refine.n.steps = 4,
  refine.top.n = 50,
  n.tiles = 250,
  hsnp.tilesize = 100,
  alim = c(-7, 2),
  blim = c(2, 4),
  clim = c(-7, 2),
  dlim = c(2, 6),
  mode = "modern",
  method = NULL,
  likelihood = NULL,
  kernel = NULL,
  gradient.search = c("thorough", "fast"),
  gradient.runs = NULL
)
```

## Arguments

- object:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object. Its single cell name and genome are used.

- path:

  Path to the integrated table.

- chroms:

  Chromosomes to fit, in the genome's naming style (e.g. `"22"` for
  hs37d5, `"chr22"` for hg38). All are checked before any fitting
  starts.

- n.cores:

  Number of cores. Currently only printed.

- logp.samples.per.step:

  Number of random parameter sets scored at each refinement step; a
  multiple of 100.

- refine.n.steps:

  Number of refinement steps.

- refine.top.n:

  Number of best parameter sets used to narrow the space. Currently
  ignored.

- n.tiles:

  Number of hSNP tiles used to approximate the likelihood.

- hsnp.tilesize:

  Number of hSNPs per tile.

- alim, blim, clim, dlim:

  Starting bounds (length-2 vectors) of the a, b, c and d parameters, on
  the log10 scale for b and d. Currently ignored.

- mode, method, likelihood, kernel:

  The fit's mode (see
  [`abmodel_mode()`](https://jluquette.github.io/r-scan2/reference/abmodel_mode.md)):
  `"modern"` (the default) fits by gradient descent on the
  whole-chromosome Kalman likelihood with the Matern-5/2 kernel;
  `"legacy"` is SCAN2's original grid search; `method`, `likelihood` and
  `kernel` override single parts of the mode. The grid-search arguments
  (`logp.samples.per.step`, `refine.n.steps`, `refine.top.n`) apply only
  to the grid search, and `n.tiles`, `hsnp.tilesize` only to the tiles
  likelihood.

- gradient.search, gradient.runs:

  Size of the gradient descent's search for starting points with the
  Kalman likelihood (`"thorough"`, the default, or `"fast"`) and the
  number of independent runs per chromosome (`NULL`: from the search
  size); see
  [`abmodel_fit_gradient()`](https://jluquette.github.io/r-scan2/reference/abmodel_fit_gradient.md).
  Gradient descent only.

## Value

A list named by chromosome. Each element is the fitting record from
[`abmodel_fit_one_chrom()`](https://jluquette.github.io/r-scan2/reference/abmodel_fit_one_chrom.md);
its `fit` element is a one-row data frame of the best parameters (`a`,
`b`, `c`, `d`, `logp`). `object` is not changed. An error if a
chromosome is not in the genome.

## Details

For each chromosome, the training hSNPs are read from the integrated
table and downsampled to `n.tiles` non-overlapping tiles of
`hsnp.tilesize` consecutive hSNPs, because the likelihood needs the
inverse of an hSNP-by-hSNP covariance matrix; the authors found ~200
tiles a good trade-off between run time and accuracy. Random (a, b, c,
d) parameter sets are then scored by log-likelihood (`logp`). Over
`refine.n.steps` steps, the sampled region of parameter space is
narrowed around the best samples. The work is done by
[`abmodel_fit_one_chrom()`](https://jluquette.github.io/r-scan2/reference/abmodel_fit_one_chrom.md).

Samples are taken in 100 chunks, so `logp.samples.per.step` must be a
multiple of 100. In the current code `n.cores` is only printed (set up
parallel workers with
[`future::plan()`](https://future.futureverse.org/reference/plan.html)),
and `refine.top.n` and the starting bounds `alim`, `blim`, `clim` and
`dlim` are not passed on: the defaults of
[`abmodel_fit_one_chrom()`](https://jluquette.github.io/r-scan2/reference/abmodel_fit_one_chrom.md)
are always used.

This takes hours for a human genome; the SCAN2 Snakemake pipeline
normally does it.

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
if (FALSE) { # \dontrun{
# Slow: scores tens of thousands of parameter sets per chromosome.
x <- make_scan(config.path=system.file("extdata", "legacy_tiny_config.yaml", package="scan2"),
    single.cell="h25")
fits <- compute_ab_fits(x, chroms="22",
    path=system.file("extdata", "legacy_tiny_production_integrated_table.tab.gz",
        package="scan2"))
fits[["22"]]$fit
} # }
```
