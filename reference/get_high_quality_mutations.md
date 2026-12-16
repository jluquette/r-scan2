# High quality mutations for building the true mutation signature

Returns the VAF-based passing calls of one mutation type. Signature
rescue builds the spectrum of true mutations from these, so this
function keeps that definition the same everywhere in scan2.

## Usage

``` r
get_high_quality_mutations(gatk, muttype = c("snv", "indel"))
```

## Arguments

- gatk:

  A
  [data.table::data.table](https://rdrr.io/pkg/data.table/man/data.table.html)
  of sites with columns `muttype` and `pass`, such as `dat(x)` for a
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object `x`.

- muttype:

  `"snv"` or `"indel"`.

## Value

The rows of `gatk` with `muttype` equal to `muttype` and `pass == TRUE`
(possibly none).

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other mutation signatures and signature-based rescue:
[`artifact_signatures`](https://jluquette.github.io/r-scan2/reference/artifact_signatures.md),
[`as_spectrum()`](https://jluquette.github.io/r-scan2/reference/as_spectrum.md),
[`compute_filter_reasons()`](https://jluquette.github.io/r-scan2/reference/compute_filter_reasons.md),
[`get_sig_score()`](https://jluquette.github.io/r-scan2/reference/get_sig_score.md),
[`mutsig_rescue_one()`](https://jluquette.github.io/r-scan2/reference/mutsig_rescue_one.md),
[`reduce_table()`](https://jluquette.github.io/r-scan2/reference/reduce_table.md),
[`sbs96()`](https://jluquette.github.io/r-scan2/reference/sbs96.md),
[`sig_homogeneity_test()`](https://jluquette.github.io/r-scan2/reference/sig_homogeneity_test.md)

## Examples

``` r
x <- example_scan2()
nrow(get_high_quality_mutations(dat(x), muttype="snv"))  # none in the tiny example
#> [1] 0
```
