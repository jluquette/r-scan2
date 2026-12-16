# Apply the static filters to every site

Applies the fixed (static) per-site filters, adding one logical test
column per filter to `@gatk` and their conjunction, `static.filter`.
[`call_mutations()`](https://jluquette.github.io/r-scan2/reference/call_mutations.md)
only passes sites with `static.filter == TRUE`.

## Usage

``` r
compute_static_filters(object, mode = c("new", "legacy"))

# S4 method for class 'SCAN2'
compute_static_filters(object, mode = c("new", "legacy"))
```

## Arguments

- object:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object with mutation models
  ([`compute_models()`](https://jluquette.github.io/r-scan2/reference/compute_models.md)),
  CIGAR data
  ([`add_cigar_data()`](https://jluquette.github.io/r-scan2/reference/add_cigar_data.md))
  and CIGAR score cutoffs
  ([`compute_excess_cigar_scores()`](https://jluquette.github.io/r-scan2/reference/compute_excess_cigar_scores.md)).

- mode:

  `"new"` (the default) or `"legacy"`; see Details.

## Value

`object` with the test columns and `static.filter` added to `@gatk` (by
reference) and `mode` recorded in `@static.filter.params`. An error if a
required slot is empty.

## Details

Thresholds come from `@static.filter.params` (see
[`parse_static_filter_params()`](https://jluquette.github.io/r-scan2/reference/parse_static_filter_params.md);
change them with
[`update_static_filter_params()`](https://jluquette.github.io/r-scan2/reference/update_static_filter_params.md)),
separately for SNVs and indels:

|  |  |
|----|----|
| Column | Passes when |
| `cigar.id.test`, `cigar.hs.test` | the site's indel (`id.score`) and clipping (`hs.score`) CIGAR scores are at least the cutoffs in `@excess.cigar.scores` |
| `lowmq.test` | bulk alt reads at low mapping quality are missing or at most `max.bulk.alt` |
| `dp.test` | single cell depth `>= min.sc.dp` and bulk depth `>= min.bulk.dp` |
| `abc.test` | `abc.pv > 0.05`: the alt read count is consistent with the local allele balance |
| `min.sc.alt.test` | single cell alt reads `>= min.sc.alt` |
| `max.bulk.alt.test` | bulk alt reads `<= max.bulk.alt` |
| `max.bulk.af.test` | bulk allele fraction `<= max.bulk.af` (skipped if `NA`) |
| `max.bulk.binom.prob.test` | `bulk.binom.prob <= max.bulk.binom.prob` (skipped if `NA`) |
| `dbsnp.test` | not in dbSNP, if `exclude.dbsnp` |
| `csf.test` | the cross-sample panel filter: if `panel.use`, the site is absent from the panel (and `panel.allow.missing`), or seen in at most `panel.max.unique.donors` donors, or `max.out <= panel.max.out` |
| `mda.indel.artifact.test` | for MDA-amplified cells, the indel is not one of the insertion classes typical of MDA artifacts (ID83 classes `1:Ins:C:3-5`, `1:Ins:T:3-5` and `2:Ins:R:2-5`: 1 bp insertions into homopolymers and 2 bp insertions into repeats) |

In `mode="legacy"` the CIGAR tests require scores strictly greater than
the cutoffs, as the original SCAN2 did. With aligners other than
BWA-MEM, which may produce no such CIGAR operations, all scores can be
equal and strict tests then fail every site; `"new"` avoids that.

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
[`compute_models()`](https://jluquette.github.io/r-scan2/reference/compute_models.md),
[`compute_mutburden()`](https://jluquette.github.io/r-scan2/reference/compute_mutburden.md),
[`compute_sensitivity_models()`](https://jluquette.github.io/r-scan2/reference/compute_sensitivity_models.md),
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
# data.table::copy() keeps the example object unchanged
y <- compute_static_filters(data.table::copy(x))
y@gatk[somatic.candidate == TRUE, .N, by=.(muttype, static.filter)]
#>    muttype static.filter     N
#>     <char>        <lgcl> <int>
#> 1:   indel         FALSE     8
#> 2:     snv         FALSE    15
#> 3:     snv          TRUE     2
```
