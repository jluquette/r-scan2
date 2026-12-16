# Score mutation channels as true or artifact by signature fitting

Fits a set of mutations as a non-negative mix of a true mutation
signature and an artifact signature, then scores each channel by how
much more likely it is to come from the artifact. Used by
[`mutsig_rescue_one()`](https://jluquette.github.io/r-scan2/reference/mutsig_rescue_one.md).

## Usage

``` r
get_sig_score(mutsigs, true.sig, artifact.sig, eps = 0.001)
```

## Arguments

- mutsigs:

  Factor of mutation channels, one per mutation, as from
  [`sbs96()`](https://jluquette.github.io/r-scan2/reference/sbs96.md) or
  [`id83()`](https://jluquette.github.io/r-scan2/reference/sbs96.md). Do
  not convert it with
  [`as_spectrum()`](https://jluquette.github.io/r-scan2/reference/as_spectrum.md)
  first.

- true.sig, artifact.sig:

  Signatures: probability vectors over the same channels.

- eps:

  Value added to each fitted weight.

## Value

A list: `postp` (the score of every channel, a named table),
`weight.true` and `weight.artifact` (fitted weights plus `eps`) and
`rel.error` (relative residual of the fit; `NaN` if `mutsigs` is empty).

## Details

The spectrum of `mutsigs` is fit with
[`pracma::lsqnonneg()`](https://rdrr.io/pkg/pracma/man/lsqnonlin.html).
`eps` is added to both weights so that their ratio always exists;
because the spectrum is normalized to sum to 1, the weights are on a
comparable scale, but `eps` can matter when a weight is small. The score
of channel `c` is
`log10(artifact.sig[c] * w.artifact) - log10(true.sig[c] * w.true)`:
above 0, the channel is more likely artifact; below 0, more likely true.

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
[`mutsig_rescue_one()`](https://jluquette.github.io/r-scan2/reference/mutsig_rescue_one.md),
[`reduce_table()`](https://jluquette.github.io/r-scan2/reference/reduce_table.md),
[`sbs96()`](https://jluquette.github.io/r-scan2/reference/sbs96.md),
[`sig_homogeneity_test()`](https://jluquette.github.io/r-scan2/reference/sig_homogeneity_test.md)

## Examples

``` r
utils::data(snv.artifact.signature.v3, package="scan2")
art <- snv.artifact.signature.v3
flat <- as_spectrum(sbs96(levels(sbs96(character(0)))))
set.seed(1)
muts <- sbs96(sample(names(art), 50, replace=TRUE, prob=art))
sc <- get_sig_score(mutsigs=muts, true.sig=flat, artifact.sig=art)
sc$weight.artifact
#> [1] 0.8948377
head(sort(sc$postp))
#> x
#>   GCC:C>G   TCG:C>G   GTT:T>A   TTC:T>A   GTA:T>C   CCC:C>G 
#> -1.397165 -1.397165 -1.397165 -1.397165 -1.397165 -1.074330 
```
