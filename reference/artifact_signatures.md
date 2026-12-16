# Artifact mutation signatures for signature-based rescue

Mutation spectra of the artifacts that SCAN2 filters, used by
[`mutsig_rescue()`](https://jluquette.github.io/r-scan2/reference/mutsig_rescue.md)
as the default `artifact.sigs`. They were derived from 52 human neurons
in Luquette et al. 2022.

## Format

Named numeric vectors of channel probabilities that sum to 1:

- `snv.artifact.signature.v3`: 96 values, one per SBS96 channel (see
  [`sbs96()`](https://jluquette.github.io/r-scan2/reference/sbs96.md)),
  named like `"ACA:C>A"`.

- `indel.artifact.signature.v1`: 83 values, one per ID83 channel (see
  [`id83()`](https://jluquette.github.io/r-scan2/reference/sbs96.md)),
  named like `"1:Del:C:0"`.

Other signatures can be given to
[`mutsig_rescue()`](https://jluquette.github.io/r-scan2/reference/mutsig_rescue.md)
in the same format, as made by `as_spectrum(sbs96(x))` or
`as_spectrum(id83(x))` (see
[`as_spectrum()`](https://jluquette.github.io/r-scan2/reference/as_spectrum.md)).
Load them with [`utils::data()`](https://rdrr.io/r/utils/data.html).

## Source

Luquette et al. 2022.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other mutation signatures and signature-based rescue:
[`as_spectrum()`](https://jluquette.github.io/r-scan2/reference/as_spectrum.md),
[`compute_filter_reasons()`](https://jluquette.github.io/r-scan2/reference/compute_filter_reasons.md),
[`get_high_quality_mutations()`](https://jluquette.github.io/r-scan2/reference/get_high_quality_mutations.md),
[`get_sig_score()`](https://jluquette.github.io/r-scan2/reference/get_sig_score.md),
[`mutsig_rescue_one()`](https://jluquette.github.io/r-scan2/reference/mutsig_rescue_one.md),
[`reduce_table()`](https://jluquette.github.io/r-scan2/reference/reduce_table.md),
[`sbs96()`](https://jluquette.github.io/r-scan2/reference/sbs96.md),
[`sig_homogeneity_test()`](https://jluquette.github.io/r-scan2/reference/sig_homogeneity_test.md)

## Examples

``` r
data(snv.artifact.signature.v3)
head(sort(snv.artifact.signature.v3, decreasing=TRUE))
#>    CCA:C>T    CCC:C>T    TCT:C>T    TCA:C>T    CCT:C>T    GCT:C>T 
#> 0.08547316 0.07113459 0.06542079 0.06182033 0.06014931 0.05727216 
data(indel.artifact.signature.v1)
sum(indel.artifact.signature.v1)
#> [1] 1
```
