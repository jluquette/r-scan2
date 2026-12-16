# The SCAN2 analysis object

A `SCAN2` object holds the full analysis of one single cell against its
matched bulk: the configuration, the table of every candidate and
germline site with its read counts and per-site test results, and the
results of each pipeline step. It is created empty by
[`make_scan()`](https://jluquette.github.io/r-scan2/reference/make_scan.md)
and filled in by the pipeline steps in this family, usually all at once
by
[`run_pipeline()`](https://jluquette.github.io/r-scan2/reference/run_pipeline.md).

## Details

Each pipeline step fills one or more slots and usually adds columns to
the `@gatk` table. Slots of steps that have not been run are `NULL`; a
step that needs an earlier one stops with a message naming it. A
whole-genome object is large: `@gatk` has a row for every candidate and
germline site. Use
[summary()](https://jluquette.github.io/r-scan2/reference/make_summary_scan2.md)
to make a much smaller
[summary.SCAN2](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)
object for sharing and plotting.

The `@gatk` table is a
[data.table::data.table](https://rdrr.io/pkg/data.table/man/data.table.html)
and pipeline steps add columns to it by reference. An object returned
from a step therefore shares that table with its input: use
[`data.table::copy()`](https://rdrr.io/pkg/data.table/man/copy.html) on
the object first to keep the input unchanged.

Objects processed in parallel cover one chunk of the genome each (their
`@region`) and are joined with
[`concat()`](https://jluquette.github.io/r-scan2/reference/concat.md).

## Slots

- `package.version`:

  Version of scan2 that made the object, from
  [`get_rscan2_version()`](https://jluquette.github.io/r-scan2/reference/get_rscan2_version.md).

- `pipeline.version`:

  Named character vector (`version`, `buildnum`, `githash`) describing
  the SCAN2 Snakemake pipeline that prepared the input files; `NA` when
  not given.

- `config`:

  The parsed configuration (a list, see
  [`read_config()`](https://jluquette.github.io/r-scan2/reference/read_config.md)).

- `region`:

  [GenomicRanges::GRanges](https://rdrr.io/pkg/GenomicRanges/man/GRanges-class.html)
  of the chunk this object covers, or `NULL` for no restriction.

- `analysis.regions`:

  [GenomicRanges::GRanges](https://rdrr.io/pkg/GenomicRanges/man/GRanges-class.html)
  of all regions analysed, from the configuration's `analysis_regions`.

- `genome.string`:

  Genome name: `"hs37d5"`, `"hg38"` or `"mm10"`.

- `genome.seqinfo`:

  The genome's
  [GenomeInfoDb::Seqinfo](https://rdrr.io/pkg/Seqinfo/man/Seqinfo-class.html).

- `single.cell`:

  Sample name of the single cell.

- `bulk`:

  Sample name of the matched bulk.

- `sex`:

  `"male"` or `"female"`, lower case.

- `amplification`:

  Whole-genome amplification method of the single cell in upper case
  (e.g. `"PTA"`, `"MDA"`), or `"UNKNOWN"`.

- `gatk`:

  The site table: one row per variant site with read counts, annotations
  and the columns added by each pipeline step. A
  [data.table::data.table](https://rdrr.io/pkg/data.table/man/data.table.html).

- `integrated.table.path`:

  Path of the integrated table the `@gatk` table was read from.

- `ab.fits`:

  Data frame of allele balance model parameters (`a`, `b`, `c`, `d`,
  `logp`), one row per chromosome. See
  [`add_ab_fits()`](https://jluquette.github.io/r-scan2/reference/add_ab_fits.md).

- `static.filter.params`:

  Static filter parameters: lists `snv` and `indel` from
  [`parse_static_filter_params()`](https://jluquette.github.io/r-scan2/reference/parse_static_filter_params.md),
  plus `mode` once
  [`compute_static_filters()`](https://jluquette.github.io/r-scan2/reference/compute_static_filters.md)
  has run.

- `ab.estimates`:

  Data frame recording the number of sites with allele balance
  estimates. See
  [`compute_ab_estimates()`](https://jluquette.github.io/r-scan2/reference/compute_ab_estimates.md).

- `mut.models`:

  Data frame recording the number of sites with mutation model p-values.
  See
  [`compute_models()`](https://jluquette.github.io/r-scan2/reference/compute_models.md).

- `cigar.data`:

  Data frame recording the number of single cell and bulk sites with
  CIGAR counts. See
  [`add_cigar_data()`](https://jluquette.github.io/r-scan2/reference/add_cigar_data.md).

- `excess.cigar.scores`:

  List (`snv`, `indel`) of the CIGAR score cutoffs. See
  [`compute_excess_cigar_scores()`](https://jluquette.github.io/r-scan2/reference/compute_excess_cigar_scores.md).

- `fdr.prior.data`:

  List (`snv`, `indel`, `mode`) of the data used to estimate FDR priors.
  See
  [`compute_fdr_prior_data()`](https://jluquette.github.io/r-scan2/reference/compute_fdr_prior_data.md).

- `fdr`:

  List (`snv`, `indel`, `mode`) recording the number of sites given an
  FDR. See
  [`compute_fdr()`](https://jluquette.github.io/r-scan2/reference/compute_fdr.md).

- `call.mutations`:

  List of call counts and settings. See
  [`call_mutations()`](https://jluquette.github.io/r-scan2/reference/call_mutations.md).

- `depth.profile`:

  List (`dptab`, `dptabs.sex`, `clamp.dp`) of joint single cell and bulk
  depth tables. See
  [`add_depth_profile()`](https://jluquette.github.io/r-scan2/reference/add_depth_profile.md).

- `binned.counts`:

  List (`sc`, `bulk`) of binned read count tables. See
  [`add_binned_counts()`](https://jluquette.github.io/r-scan2/reference/add_binned_counts.md).

- `mutburden`:

  List (`snv`, `indel`) of mutation burden estimates. See
  [`compute_mutburden()`](https://jluquette.github.io/r-scan2/reference/compute_mutburden.md).

- `mutsig.rescue`:

  Results of mutation signature-based rescue, or `NULL`.

- `spatial.sensitivity`:

  List of the tiled sensitivity covariates, models and burden estimates.
  See
  [`add_sensitivity_covariates()`](https://jluquette.github.io/r-scan2/reference/add_sensitivity_covariates.md)
  and
  [`compute_sensitivity_models()`](https://jluquette.github.io/r-scan2/reference/compute_sensitivity_models.md).

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other scan2 objects: building and pipeline steps:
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
x
#> # SCAN2 
#> # r-scan2 package version: 2.0.0.9000- 
#> # SCAN2 pipeline version: NA, buildnum: NA, githash: NA
#> #   Region: 1 intervals
#> #   Genome: hs37d5 
#> #   Amplification protocol: MDA 
#> #   Single cell ID: h25 
#> #   Bulk ID: hunamp 
#> #   Sex assigned at birth: female 
#> #   GATK: 2450 raw sites
#> #   AB model training hSNPs: 775 phasing: 1|0=441, 0|1=334 
#> #       OBSERVED VAF correlation between neighboring hSNPs:
#> #           <10 bp 0.99 | <100 bp 0.978 | <1000 bp 0.89 | <10 kbp 0.808 | <100 kbp 0.173 
#> #         56 resampled hSNPs
#> #         48 resampled hIndels
#> #   AB model parameters:
#> #       average (over chromosomes): a=-1.783, b=1603.077, c=1.114, d=12037.483
#> #   Allele balance:
#> #       mean (0 is neutral): -0.274 
#> #       uncertainty (Q25, median, Q75): 0.347 0.559 1.112 
#> #       mean at training hSNPs: -0.55 
#> #       (ab, VAF) correlation at training hSNPs: 0.627 
#> #   Mutation models: computed
#> #   CIGAR data: single cell: 93 sites, bulk: 93 sites
#> #   Static filters: mode=new
#> #          snv:        2 retained     1853 removed        0 NA
#> #        indel:        0 retained      595 removed        0 NA
#> #   FDR prior data: mode=new
#> #          snv:       17 candidates      617 germline hets        1 max burden
#> #        indel:        6 candidates      103 germline hets        0 max burden
#> #   Depth profile: 
#> #   mean depth: single cell: 39.85x,   bulk: 45.17x (max DP set to 500)
#> #          snv: genome <:   min. bulk DP 1.3%,   min. sc DP 8.6%,   either 9.4%
#> #        indel: genome <:   min. bulk DP 1.3%,   min. sc DP 8.6%,   either 9.4%
#> #   Somatic mutation calls: target.fdr=0.010
#> #          snv:        0 called       10 resampled training calls
#> #        indel:        0 called        0 resampled training calls
#> #       indel calls shared between cells have been suppressed (insufficient number of unique individuals in cross-sample filter
#> #   Somatic mutation burden: trimmed mean using mutations in middle 50% of depth distn
#> #          snv autos:     NA calls,   NA% sens,   NA callable Gbp,   NA muts/haploid Gbp,   NA muts per genome (INVALID: insufficient germline sites (56))
#> Warning: indel mutation burden estimates ARE NOT VALID (cross-sample panel insufficiency)!
#> #        indel autos:     NA calls,   NA% sens,   NA callable Gbp,   NA muts/haploid Gbp,   NA muts per genome (INVALID: insufficient germline sites (48)) (INVALID: cross-sample panel insufficient)
#> #   Mutation rescue by signature: (not computed)
#> #   Spatial sensitivity: applies only to VAF-based calling (NOT mutsig rescue!)
#> #       tiles of width 1000, neighborhood size for training hSNPs 21000 (10 tiles)
#> #                  either allele              maj allele               min allele
#> #              germ.   predicted (SD)   germ.   predicted (SD)   germ.   predicted (SD)
#> #          snv: 1.4%   1.5% +/- 4.0   2.8%   2.6% +/- 7.1   0.3%   0.0% +/- 0.0
#> #        indel: 0.0%   0.0% +/- 0.0   0.0%   0.0% +/- 0.0   0.0%   0.0% +/- 0.0
x@single.cell
#> [1] "h25"
head(x@gatk[, .(chr, pos, refnt, altnt, muttype, scalt, dp, pass)])
#>       chr      pos  refnt  altnt muttype scalt    dp   pass
#>    <char>    <int> <char> <char>  <char> <int> <int> <lgcl>
#> 1:     22 30001447      G      A     snv    12    24  FALSE
#> 2:     22 30002130      G      A     snv    10    20  FALSE
#> 3:     22 30002440      T      G     snv     9    27  FALSE
#> 4:     22 30002602     AT      A   indel    13    24  FALSE
#> 5:     22 30002603      T      G     snv    11    24  FALSE
#> 6:     22 30004929      C      T     snv    17    45  FALSE
```
