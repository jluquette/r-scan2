# Small SCAN2 objects for examples

Runs the full SCAN2 analysis on the tiny test data shipped with scan2 (2
Mb of chromosome 22 from the legacy test set, hs37d5) and returns the
result. Help page examples use it so that they run on real output.

## Usage

``` r
example_scan2(summary = FALSE)
```

## Arguments

- summary:

  If `TRUE`, return the
  [summary.SCAN2](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)
  of the object instead of the object.

## Value

A [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
object, or its summary.

## Details

The first call takes about 40 seconds on one core; later calls in the
same R session return the cached objects. Console output and the
warnings that tiny data causes (e.g. mutation burdens that cannot be
estimated reliably from 2 Mb) are suppressed. The data are far too small
for any scientific use.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

[`testpipe()`](https://jluquette.github.io/r-scan2/reference/testpipe.md),
which builds the same object and checks it.

Other testing:
[`test_output()`](https://jluquette.github.io/r-scan2/reference/test_output.md),
[`testpipe()`](https://jluquette.github.io/r-scan2/reference/testpipe.md)

## Examples

``` r
# \donttest{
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
# }
```
