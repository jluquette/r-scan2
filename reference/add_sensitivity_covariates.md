# Add the covariates for spatial sensitivity models

Builds the genome-wide table of small tiles (1 kb in the SCAN2 pipeline)
used to model how sensitivity to somatic mutations varies along the
genome. Each tile gets covariates that affect sensitivity, and counts of
germline training sites and somatic calls, which
[`compute_sensitivity_models()`](https://jluquette.github.io/r-scan2/reference/compute_sensitivity_models.md)
then models.

## Usage

``` r
add_sensitivity_covariates(
  object,
  abmodel.covs.path,
  depth.covs.path,
  neighborhood.tiles = 10
)

# S4 method for class 'SCAN2'
add_sensitivity_covariates(
  object,
  abmodel.covs.path,
  depth.covs.path,
  neighborhood.tiles = 10
)
```

## Arguments

- object:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object with mutations called
  ([`call_mutations()`](https://jluquette.github.io/r-scan2/reference/call_mutations.md)).

- abmodel.covs.path, depth.covs.path:

  Paths to bgzipped, tabix-indexed tables of allele balance model and
  depth covariates for the same tiles, in the same order. Both start
  with columns `chr`, `start`, `end`.

- neighborhood.tiles:

  Half the size of each tile's neighbourhood. The window is
  `2*neighborhood.tiles` tiles: the `neighborhood.tiles - 1` tiles
  before the tile, the tile itself and the `neighborhood.tiles` tiles
  after it. The default of 10 suits 1 kb tiles: for PTA, covariance
  analysis suggests most local allele balance information is within 10
  kb.

## Value

`object` with `@spatial.sensitivity` set to a list: `data`, the tile
table (a
[data.table::data.table](https://rdrr.io/pkg/data.table/man/data.table.html));
`tilewidth`, the width of the first tile; and `neighborhood.tiles`.
Results of an earlier
[`compute_sensitivity_models()`](https://jluquette.github.io/r-scan2/reference/compute_sensitivity_models.md)
are discarded.

## Details

The tile table is made by joining two precomputed tables: allele balance
model covariates (e.g. `gp.mu`, `gp.sd`) and depth covariates (e.g.
`mean.sc.dp`, `mean.bulk.dp`). Then, for each sex chromosome of the
genome covered by the analysis, a logical column `is.<chrom>` marks its
tiles, so sex chromosomes can be modelled with the autosomes despite
their different sensitivity.

For SNVs and indels, counts per tile are added, prefixed by the mutation
type: training sites (`n.training*`), training sites that pass
(`n.training.passed*`), somatic calls (`n.calls*`), each split by
whether the site is on the more or less amplified allele (`maj`, `min`),
and counts over a neighbourhood of `2*neighborhood.tiles` tiles around
each tile (`*neighborhood`; see
[`count_germline_sites_for_sens()`](https://jluquette.github.io/r-scan2/reference/count_germline_sites_for_sens.md)).
The neighbourhood count measures how much nearby data the allele balance
model has, beyond what `gp.sd` captures.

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
[`call_mutations()`](https://jluquette.github.io/r-scan2/reference/call_mutations.md),
[`compute_ab_estimates()`](https://jluquette.github.io/r-scan2/reference/compute_ab_estimates.md),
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
x <- example_scan2()
y <- add_sensitivity_covariates(x,
    abmodel.covs.path=system.file("extdata", "legacy_tiny_abmodel_covariates.tab.gz",
        package="scan2"),
    depth.covs.path=system.file("extdata", "legacy_tiny_depth_covariates.tab.gz",
        package="scan2"))
#> Counting germline training snv sites..
#> Counting somatic snv calls..
#> Counting germline training indel sites..
#> Counting somatic indel calls..
y@spatial.sensitivity$tilewidth
#> [1] 1000
y@spatial.sensitivity$data[snv.n.training > 0][1:3]
#>      chr    start      end      gp.mu     gp.sd mean.sc.dp mean.bulk.dp
#>    <int>    <int>    <int>      <num>     <num>      <num>        <num>
#> 1:    22 30001001 30002000 -0.1458819 0.2808553     22.333       43.605
#> 2:    22 30002001 30003000 -0.2862383 0.2156863     27.361       45.723
#> 3:    22 30004001 30005000 -0.4166838 0.2841609     26.106       37.621
#>    bases.gt.snv.sc.min.dp bases.gt.snv.bulk.min.dp bases.gt.indel.sc.min.dp
#>                     <int>                    <int>                    <int>
#> 1:                   1000                     1000                     1000
#> 2:                   1000                     1000                     1000
#> 3:                    918                     1000                      918
#>    bases.gt.indel.bulk.min.dp snv.n.training snv.n.training.maj
#>                         <int>          <int>              <int>
#> 1:                       1000              1                  1
#> 2:                       1000              3                  1
#> 3:                       1000              1                  0
#>    snv.n.training.min snv.n.training.passed snv.n.training.passed.maj
#>                 <int>                 <int>                     <int>
#> 1:                  0                     0                         0
#> 2:                  2                     0                         0
#> 3:                  1                     0                         0
#>    snv.n.training.passed.min snv.n.training.neighborhood snv.n.calls
#>                        <int>                       <int>       <int>
#> 1:                         0                           8           0
#> 2:                         0                           8           0
#> 3:                         0                           9           0
#>    snv.n.calls.maj snv.n.calls.min snv.n.neighborhood indel.n.training
#>              <int>           <int>              <int>            <int>
#> 1:               0               0                  0                0
#> 2:               0               0                  0                1
#> 3:               0               0                  0                0
#>    indel.n.training.maj indel.n.training.min indel.n.training.passed
#>                   <int>                <int>                   <int>
#> 1:                    0                    0                       0
#> 2:                    1                    0                       0
#> 3:                    0                    0                       0
#>    indel.n.training.passed.maj indel.n.training.passed.min
#>                          <int>                       <int>
#> 1:                           0                           0
#> 2:                           0                           0
#> 3:                           0                           0
#>    indel.n.training.neighborhood indel.n.calls indel.n.calls.maj
#>                            <int>         <int>             <int>
#> 1:                             3             0                 0
#> 2:                             3             0                 0
#> 3:                             3             0                 0
#>    indel.n.calls.min indel.n.neighborhood
#>                <int>                <int>
#> 1:                 0                    0
#> 2:                 0                    0
#> 3:                 0                    0
```
