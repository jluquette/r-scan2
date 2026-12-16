# Test whether a cell's mutation spectrum fits the true signature

Tests whether a cell's mutations could plausibly be a sample from the
true mutation signature. A low p-value suggests the cell's spectrum
differs from the others', e.g. because of a different mutational process
or artifacts.
[`mutsig_rescue()`](https://jluquette.github.io/r-scan2/reference/mutsig_rescue.md)
runs it on every cell.

## Usage

``` r
sig_homogeneity_test(object, true.sig, muttype = c("snv", "indel"))

sig_homogeneity_test_vs_sig(true.muts, true.sig, n.samples = 1e+05, seed = 10)
```

## Arguments

- object:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object.

- true.sig:

  Signature of true mutations: a probability vector over the SBS96 or
  ID83 channels.

- muttype:

  `"snv"` or `"indel"`.

- true.muts:

  Table of mutation counts per channel, in the channel order of
  `true.sig` (e.g. `table(sbs96(mutsigs))`).

- n.samples:

  Number of random spectra.

- seed:

  Random seed, for reproducibility.

## Value

The p-value, between 0 and 1. With no mutations it is 0.

## Details

`sig_homogeneity_test()` counts the cell's high quality calls (see
[`get_high_quality_mutations()`](https://jluquette.github.io/r-scan2/reference/get_high_quality_mutations.md))
per channel and calls `sig_homogeneity_test_vs_sig()`. That is a Monte
Carlo exact multinomial test: it draws `n.samples` spectra with the same
number of mutations from `true.sig` and returns the fraction that are
less probable than the observed one.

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
[`reduce_table()`](https://jluquette.github.io/r-scan2/reference/reduce_table.md),
[`sbs96()`](https://jluquette.github.io/r-scan2/reference/sbs96.md)

## Examples

``` r
utils::data(snv.artifact.signature.v3, package="scan2")
art <- snv.artifact.signature.v3
set.seed(2)
obs <- table(sbs96(sample(names(art), 40, replace=TRUE, prob=art)))
sig_homogeneity_test_vs_sig(obs, art, n.samples=1000)   # drawn from art: large
#> [1] 0.617
flat <- as_spectrum(sbs96(levels(sbs96(character(0)))))
sig_homogeneity_test_vs_sig(obs, flat, n.samples=1000)  # does not fit: small
#> [1] 0
```
