# Candidate sites for mutation signature rescue

Reduces a site table to the small set of sites that signature rescue
considers, and labels each with the reasons it was not called.

## Usage

``` r
reduce_table(gatk, target.fdr)
```

## Arguments

- gatk:

  A
  [data.table::data.table](https://rdrr.io/pkg/data.table/man/data.table.html)
  of sites, such as `dat(x)` for a
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object `x`, with the static filter, FDR and test columns.

- target.fdr:

  Target FDR used to compute the filter reasons.

## Value

A new
[data.table::data.table](https://rdrr.io/pkg/data.table/man/data.table.html)
of the selected rows of `gatk`, with an added column `filter.reasons`.

## Details

Rescue only applies to sites that pass the static filters and would pass
at a target FDR of 50% (`lysis.fdr` and `mda.fdr` both at most 0.5); the
recommended target FDR is 1%. The filter reasons are computed by
[`compute_filter_reasons()`](https://jluquette.github.io/r-scan2/reference/compute_filter_reasons.md)
at `target.fdr`.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other mutation signatures and signature-based rescue:
[`artifact_signatures`](https://jluquette.github.io/r-scan2/reference/artifact_signatures.md),
[`as_spectrum()`](https://jluquette.github.io/r-scan2/reference/as_spectrum.md),
[`compute_filter_reasons()`](https://jluquette.github.io/r-scan2/reference/compute_filter_reasons.md),
[`get_high_quality_mutations()`](https://jluquette.github.io/r-scan2/reference/get_high_quality_mutations.md),
[`get_sig_score()`](https://jluquette.github.io/r-scan2/reference/get_sig_score.md),
[`mutsig_rescue_one()`](https://jluquette.github.io/r-scan2/reference/mutsig_rescue_one.md),
[`sbs96()`](https://jluquette.github.io/r-scan2/reference/sbs96.md),
[`sig_homogeneity_test()`](https://jluquette.github.io/r-scan2/reference/sig_homogeneity_test.md)

## Examples

``` r
x <- example_scan2()
r <- reduce_table(dat(x), target.fdr=0.01)
table(r$filter.reasons)
#> < table of extent 0 >
```
