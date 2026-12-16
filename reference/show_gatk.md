# Print one section of a SCAN2 object

Each `show_*()` function prints one section of the text that is shown
when a
[SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
object is printed: the status of one pipeline step and its key numbers.
Call one to look at just that part. Each section prints "(no data)",
"(not computed)" or similar when its step has not been run.

## Usage

``` r
# S4 method for class 'SCAN2'
show(object)

show_gatk(object)

# S4 method for class 'SCAN2'
show_gatk(object)

show_abmodel_training_sites(object)

# S4 method for class 'SCAN2'
show_abmodel_training_sites(object)

show_abmodel_params(object)

# S4 method for class 'SCAN2'
show_abmodel_params(object)

show_abmodel_ab_distn(object)

# S4 method for class 'SCAN2'
show_abmodel_ab_distn(object)

show_abmodel(object)

# S4 method for class 'SCAN2'
show_abmodel(object)

show_mut_models(object)

# S4 method for class 'SCAN2'
show_mut_models(object)

show_cigar_data(object)

# S4 method for class 'SCAN2'
show_cigar_data(object)

show_static_filters(object)

# S4 method for class 'SCAN2'
show_static_filters(object)

show_fdr_prior(object)

# S4 method for class 'SCAN2'
show_fdr_prior(object)

show_depth_profile(object)

# S4 method for class 'SCAN2'
show_depth_profile(object)

show_call_mutations(object)

# S4 method for class 'SCAN2'
show_call_mutations(object)

show_one_mutburden(object, mt, chrtype, mb)

show_mutburden(object)

# S4 method for class 'SCAN2'
show_mutburden(object)

show_mutsig_rescue(object)

# S4 method for class 'SCAN2'
show_mutsig_rescue(object)

show_spatial_sensitivity(object)

# S4 method for class 'SCAN2'
show_spatial_sensitivity(object)
```

## Arguments

- object:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object.

- mt:

  For `show_one_mutburden()`: mutation type, `"snv"` or `"indel"`.

- chrtype:

  For `show_one_mutburden()`: label of the chromosome set, `"autosomal"`
  or a sex chromosome name; only its first 5 characters are printed.

- mb:

  For `show_one_mutburden()`: one row of a burden table from
  [`compute_mutburden()`](https://jluquette.github.io/r-scan2/reference/compute_mutburden.md)
  (the middle 50% row), with columns `ncalls`, `callable.sens`,
  `callable.bp`, `rate.per.gb`, `reason` and `unsupported.filters`.

## Value

`NULL`, invisibly. Called for the printed output.

## Details

Sections, in the order printed by `show()`:

- `show_gatk()`: number of raw sites in the GATK table.

- `show_abmodel()`: the three allele balance model sections below.

- `show_abmodel_training_sites()`: number of training hSNPs by phase,
  the observed VAF correlation between neighboring hSNPs at distances up
  to 10 bp, 100 bp, 1 kb, 10 kb and 100 kb (autosomes only), and the
  number of resampled hSNPs and hIndels.

- `show_abmodel_params()`: model parameters `a`, `b`, `c`, `d` averaged
  over chromosomes.

- `show_abmodel_ab_distn()`: mean and quartiles of the allele balance
  estimate and its uncertainty on autosomes, and, at training hSNPs, the
  mean estimate and its correlation with VAF.

- `show_mut_models()`: whether mutation models are computed.

- `show_cigar_data()`: number of single cell and bulk sites with CIGAR
  data.

- `show_static_filters()`: SNVs and indels retained, removed or `NA` by
  static filters.

- `show_fdr_prior()`: candidates, germline hets and maximum burden used
  for the FDR prior.

- `show_depth_profile()`: mean depth of the single cell and bulk, and
  the percentage of the genome below the minimum depths for calling.

- `show_call_mutations()`: target FDR, number of calls and of resampled
  training sites called, and whether indel calls were suppressed.

- `show_mutburden()`: burden lines for SNVs and indels on autosomes and
  on each sex chromosome, using the middle 50% of the depth
  distribution. Each line is printed by `show_one_mutburden()` and
  marked INVALID when the burden cannot be used.

- `show_mutsig_rescue()`: rescue target FDR, calls rescued among
  candidates, relative error and signature weights.

- `show_spatial_sensitivity()`: tile settings and germline and predicted
  somatic sensitivity for either, the major and the minor allele.

The section functions only have methods for `SCAN2` objects. Printing a
[summary.SCAN2](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)
object uses its own `show()` method.

## Methods (by class)

- `show(SCAN2)`: Print a whole
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object: a header (versions, genome, cell and bulk IDs, sex, region)
  followed by each `show_*()` section in pipeline order. Called when an
  object is auto-printed.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## Examples

``` r
x <- example_scan2()
show_gatk(x)
#> #   GATK: 2450 raw sites
show_abmodel(x)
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
show_depth_profile(x)
#> #   Depth profile: 
#> #   mean depth: single cell: 39.85x,   bulk: 45.17x (max DP set to 500)
#> #          snv: genome <:   min. bulk DP 1.3%,   min. sc DP 8.6%,   either 9.4%
#> #        indel: genome <:   min. bulk DP 1.3%,   min. sc DP 8.6%,   either 9.4%
show_call_mutations(x)
#> #   Somatic mutation calls: target.fdr=0.010
#> #          snv:        0 called       10 resampled training calls
#> #        indel:        0 called        0 resampled training calls
#> #       indel calls shared between cells have been suppressed (insufficient number of unique individuals in cross-sample filter
show_mutburden(x)
#> #   Somatic mutation burden: trimmed mean using mutations in middle 50% of depth distn
#> #          snv autos:     NA calls,   NA% sens,   NA callable Gbp,   NA muts/haploid Gbp,   NA muts per genome (INVALID: insufficient germline sites (56))
#> Warning: indel mutation burden estimates ARE NOT VALID (cross-sample panel insufficiency)!
#> #        indel autos:     NA calls,   NA% sens,   NA callable Gbp,   NA muts/haploid Gbp,   NA muts per genome (INVALID: insufficient germline sites (48)) (INVALID: cross-sample panel insufficient)
show_one_mutburden(x, mt="snv", chrtype="autosomal",
    mb=x@mutburden$snv$autosomal[2, ])
#> #          snv autos:     NA calls,   NA% sens,   NA callable Gbp,   NA muts/haploid Gbp,   NA muts per genome (INVALID: insufficient germline sites (56))
```
