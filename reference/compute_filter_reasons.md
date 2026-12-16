# Reasons each site was or was not called

Gives each site a label of why it was called or filtered, such as
`PASS`, `RESCUE`, `dbsnp` or `pre.amplification.artifact`. These are the
FILTER values written to VCF files, and the basis for choosing signature
rescue candidates.

## Usage

``` r
compute_filter_reasons(
  gatk,
  target.fdr,
  simple.filters = FALSE,
  return.filter.descriptions = FALSE
)
```

## Arguments

- gatk:

  A
  [data.table::data.table](https://rdrr.io/pkg/data.table/man/data.table.html)
  of sites with the test, FDR and `pass` columns, such as `dat(x)` for a
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object `x`. The `RESCUE` label is used only if a `rescue` column
  exists.

- target.fdr:

  Target FDR to compare `lysis.fdr` and `mda.fdr` with.

- simple.filters:

  If `TRUE`, give one label per site (fast); if `FALSE`, all applicable
  labels.

- return.filter.descriptions:

  If `TRUE`, return the named vector of label descriptions instead; the
  other arguments are ignored.

## Value

A character vector with one entry per row of `gatk`. With
`simple.filters=FALSE`, a passing site's string starts with `PASS` and a
site failing nothing is `""`. With `return.filter.descriptions=TRUE`, a
named character vector of descriptions.

## Details

With `simple.filters=FALSE`, every failing test is listed, separated by
`;`. A test whose value is `NA` (e.g. many tests when depth is 0, or the
cross-sample filter for sites not in the panel) counts as failed. This
is slow: about 10 minutes and a lot of memory for a complete table.

With `simple.filters=TRUE`, about 100 times faster, only the first
applicable label is given, in the order `PASS`, `RESCUE`,
`cross.sample.filter`, `hard.filters` (any static filter),
`pre.amplification.artifact`, `amplification.artifact`, `abc`, else `.`.

The labels are:

|  |  |
|----|----|
| Label | Meaning |
| `PASS` | VAF-based passing call (no signature information used) |
| `RESCUE` | Passing call found by signature-based rescue; may be biased toward particular signatures |
| `abc` | Fails the allele balance consistency test |
| `pre.amplification.artifact` | Consistent with an artifact in DNA before amplification (VAF of about AF/2); `lysis.fdr` above the target |
| `amplification.artifact` | Consistent with an artifact in the first round of amplification (about AF/4); `mda.fdr` above the target |
| `hard.filters` | Some static filter failed (`simple.filters=TRUE` only) |
| `cigar.id` | Excess CIGAR insertion/deletion operations compared to bulk |
| `cigar.hs` | Excess CIGAR soft/hard clipping compared to bulk |
| `bulk.lowmq` | Low mapping quality supporting reads in bulk |
| `min.dp` | Too little depth in the single cell |
| `min.sc.alt` | Too few supporting reads in the single cell |
| `max.bulk.alt` | Too many supporting reads in bulk |
| `max.bulk.af` | VAF too high in bulk |
| `max.bulk.binom.prob` | Probability of a bulk heterozygote too high |
| `cross.sample.filter` | Recurrent in the cross-sample panel (only indels are filtered) |
| `dbsnp` | In dbSNP: likely a germline variant missed in bulk |

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other mutation signatures and signature-based rescue:
[`artifact_signatures`](https://jluquette.github.io/r-scan2/reference/artifact_signatures.md),
[`as_spectrum()`](https://jluquette.github.io/r-scan2/reference/as_spectrum.md),
[`get_high_quality_mutations()`](https://jluquette.github.io/r-scan2/reference/get_high_quality_mutations.md),
[`get_sig_score()`](https://jluquette.github.io/r-scan2/reference/get_sig_score.md),
[`mutsig_rescue_one()`](https://jluquette.github.io/r-scan2/reference/mutsig_rescue_one.md),
[`reduce_table()`](https://jluquette.github.io/r-scan2/reference/reduce_table.md),
[`sbs96()`](https://jluquette.github.io/r-scan2/reference/sbs96.md),
[`sig_homogeneity_test()`](https://jluquette.github.io/r-scan2/reference/sig_homogeneity_test.md)

## Examples

``` r
x <- example_scan2()
compute_filter_reasons(dat(x)[1:5], target.fdr=0.01)
#> [1] "pre.amplification.artifact;bulk.lowmq;max.bulk.alt;dbsnp"                       
#> [2] "pre.amplification.artifact;bulk.lowmq;max.bulk.alt;dbsnp"                       
#> [3] "pre.amplification.artifact;amplification.artifact;bulk.lowmq;max.bulk.alt;dbsnp"
#> [4] "bulk.lowmq;max.bulk.alt;dbsnp"                                                  
#> [5] "pre.amplification.artifact;bulk.lowmq;max.bulk.alt;dbsnp"                       
compute_filter_reasons(dat(x)[1:5], target.fdr=0.01, simple.filters=TRUE)
#> [1] "hard.filters" "hard.filters" "hard.filters" "hard.filters" "hard.filters"
names(compute_filter_reasons(return.filter.descriptions=TRUE))
#>  [1] "PASS"                       "RESCUE"                    
#>  [3] "abc"                        "pre.amplification.artifact"
#>  [5] "amplification.artifact"     "hard.filters"              
#>  [7] "cigar.id"                   "cigar.hs"                  
#>  [9] "bulk.lowmq"                 "min.dp"                    
#> [11] "min.sc.alt"                 "max.bulk.alt"              
#> [13] "max.bulk.af"                "max.bulk.binom.prob"       
#> [15] "cross.sample.filter"        "dbsnp"                     
```
