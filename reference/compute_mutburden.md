# Extrapolate genome-wide somatic mutation burdens

Estimates how many somatic SNVs and indels the cell carries genome-wide,
by correcting the number of calls for calling sensitivity and scaling up
from the bases that could be analyzed to the whole genome. This is a
step of the SCAN2 pipeline, run after
[`call_mutations()`](https://jluquette.github.io/r-scan2/reference/call_mutations.md)
and
[`digest_depth_profile()`](https://jluquette.github.io/r-scan2/reference/digest_depth_profile.md);
read the result with
[`mutburden()`](https://jluquette.github.io/r-scan2/reference/mutburden.md).
`compute_mutburden_helper()` does the calculation for one set of
chromosomes from plain tables.

## Usage

``` r
compute_mutburden(object, dna.content.gbp = get_gbp_by_genome(object))

# S4 method for class 'SCAN2'
compute_mutburden(object, dna.content.gbp = get_gbp_by_genome(object))

compute_mutburden_helper(
  germline,
  somatic,
  sfp,
  dptab,
  copy.number,
  dna.content.gbp
)
```

## Arguments

- object:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object on which
  [`call_mutations()`](https://jluquette.github.io/r-scan2/reference/call_mutations.md)
  and
  [`digest_depth_profile()`](https://jluquette.github.io/r-scan2/reference/digest_depth_profile.md)
  have been run.

- dna.content.gbp:

  DNA content to extrapolate to, in billions of base pairs: the region's
  length times `copy.number`, so the burden is per cell.

- germline:

  A
  [data.table::data.table](https://rdrr.io/pkg/data.table/man/data.table.html)
  of resampled germline training sites with columns `dp` (single cell
  depth), `bulk.dp` and `training.pass` (whether the site would be
  called).

- somatic:

  A
  [data.table::data.table](https://rdrr.io/pkg/data.table/man/data.table.html)
  of called somatic mutations with columns `dp`, `bulk.dp` and `pass`.

- sfp:

  Static filter parameters for one mutation type, as in
  `object@static.filter.params$snv`. Uses `min.bulk.dp`, `max.bulk.alt`,
  `max.bulk.af` and `max.bulk.binom.prob`.

- dptab:

  Joint depth table: a matrix of base counts whose rows are single cell
  depths and columns bulk depths, both starting at 0, as made by
  [`digest_depth_2sample()`](https://jluquette.github.io/r-scan2/reference/read_depth_2sample.md).

- copy.number:

  Number of copies of the chromosomes (2 for autosomes).

## Value

`compute_mutburden()` returns `object` with its `mutburden` slot set: a
list with elements `snv` and `indel`, each a list of
`pre.genotyping.burden` (the upper bound on true mutations among the
candidates, from
[`compute_fdr_prior_data_for_candidates()`](https://jluquette.github.io/r-scan2/reference/compute_fdr_prior_data_for_candidates.md)),
`autosome.chroms`, `autosomal` (a table from
`compute_mutburden_helper()`) and `sex` (a list of such tables, one per
sex chromosome in the analysis).

`compute_mutburden_helper()` returns a data.frame with one row per depth
group: lowest 25%, middle 50% (the estimate to use) and highest 25%.
Columns are `ncalls`, `callable.sens`, `callable.bp`, `callable.burden`,
`copy.number`, `rate.per.gb` (mutations per haploid Gbp), `burden`,
`somatic.sens` (all calls divided by `burden`), `unsupported.filters`
and `reason`. When there are fewer than 100 germline sites, or the depth
quartiles are not distinct (usually because over 25% of sites have depth
0), the estimates are `NA`, a warning is given and `reason` says why.

## Details

Sensitivity depends on sequencing depth, so the estimate uses a trimmed
approach. The depths of the resampled germline training sites are split
into quartiles; the lowest 25% (low sensitivity) and highest 25% (high
sensitivity) are set aside and the "middle 50%" is used. Within each
depth group:

- sensitivity is the fraction of resampled germline het sites with bulk
  depth at least `min.bulk.dp` that pass calling (`training.pass`);

- `callable.burden` is the number of passing somatic calls divided by
  that sensitivity;

- `callable.bp` is the number of bases in that single cell depth group
  with bulk depth at least `min.bulk.dp`, from the depth table;

- the rate per haploid Gbp is
  `callable.burden / callable.bp * 1e9 / copy.number`, and `burden` is
  that rate times `dna.content.gbp`.

Only resampled training sites are used for sensitivity because germline
hets are, on average, closer to other hets than somatic candidates are,
which gives them better allele balance estimates and would overestimate
sensitivity. The quartiles are taken over all resampled training sites,
before the single cell and bulk minimum depth filters. Raising those
minimums above the upper quartile therefore drives sensitivity in the
middle 50% to 0. Germline hets and somatic mutations are affected
equally by the depth filters, so the estimate stays valid otherwise.

Autosomes are treated as diploid. Each sex chromosome is estimated
separately, as haploid in a male and diploid in a female, using its own
depth table and its length in the genome's Seqinfo. In a female, chrY is
not removed; ignore its estimate. The burden is invalid if the bulk
filters allow clonal mutations (`max.bulk.alt > 0`, or `max.bulk.af` or
`max.bulk.binom.prob` strictly between 0 and 1); a warning is given and
`unsupported.filters` is `TRUE`.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## Warning

The minimum depth filters (`min.sc.dp`, `min.bulk.dp`) are not used to
define the depth quartiles: these are always taken over all resampled
training sites. If the minimums are raised too far (above the upper
quartile of single cell depth at those sites), they exclude every site
in the middle 50%, sensitivity there drops to 0 and the burden is
meaningless (a division by 0). This has caused problems in real
analyses. When changing the depth filters, check the `callable.sens` and
`callable.bp` of the middle 50% in the result.

## See also

[`mutburden()`](https://jluquette.github.io/r-scan2/reference/mutburden.md)
to read the estimates.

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
[`compute_models()`](https://jluquette.github.io/r-scan2/reference/compute_models.md),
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
x <- example_scan2()
# The tiny example has only 56 resampled germline sites, too few for an
# estimate: the burdens are NA and compute_mutburden() warns.
x <- suppressWarnings(compute_mutburden(x))
x@mutburden$snv$autosomal
#>     ncalls callable.sens callable.bp callable.burden copy.number rate.per.gb
#> 1       NA            NA          NA              NA           2          NA
#> 1.1     NA            NA          NA              NA           2          NA
#> 1.2     NA            NA          NA              NA           2          NA
#>     burden somatic.sens unsupported.filters                           reason
#> 1       NA           NA               FALSE insufficient germline sites (56)
#> 1.1     NA           NA               FALSE insufficient germline sites (56)
#> 1.2     NA           NA               FALSE insufficient germline sites (56)

# The calculation on simulated tables
set.seed(1)
germ <- data.table::data.table(dp=rpois(1000, 30), bulk.dp=rpois(1000, 30))
germ[, training.pass := runif(.N) < 0.4]
#>          dp bulk.dp training.pass
#>       <int>   <int>        <lgcl>
#>    1:    26      28          TRUE
#>    2:    37      34         FALSE
#>    3:    36      32         FALSE
#>    4:    32      27          TRUE
#>    5:    21      29         FALSE
#>   ---                            
#>  996:    36      25         FALSE
#>  997:    23      34         FALSE
#>  998:    26      39         FALSE
#>  999:    27      35          TRUE
#> 1000:    29      32         FALSE
som <- data.table::data.table(dp=rpois(50, 30), bulk.dp=40, pass=TRUE)
dptab <- matrix(1e6, nrow=101, ncol=101, dimnames=list(0:100, 0:100))
sfp <- list(min.bulk.dp=11, max.bulk.alt=0, max.bulk.af=1, max.bulk.binom.prob=1)
compute_mutburden_helper(germ, som, sfp, dptab, copy.number=2, dna.content.gbp=5.845)
#>   ncalls callable.sens callable.bp callable.burden copy.number rate.per.gb
#> 1      8     0.3564014    1.35e+09        22.44660           2    8.313556
#> 2     31     0.3687636    6.30e+08        84.06471           2   66.718021
#> 4     11     0.3493976    1.26e+09        31.48276           2   12.493158
#>      burden somatic.sens unsupported.filters reason
#> 1  48.59274    1.0289604               FALSE       
#> 2 389.96683    0.1282160               FALSE       
#> 4  73.02251    0.6847204               FALSE       
```
