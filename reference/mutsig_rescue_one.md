# Rescue mutations in one cell by mutation signature

Rescues candidate mutations of one type in a
[SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
object whose only reason for failing was a likely pre-amplification
artifact, when their mutation channel is much more typical of true
mutations than of artifacts.
[`mutsig_rescue()`](https://jluquette.github.io/r-scan2/reference/mutsig_rescue.md)
runs it on many cells with a shared true signature.

## Usage

``` r
mutsig_rescue_one(
  object,
  artifact.sig,
  true.sig,
  target.fdr = object@call.mutations$target.fdr,
  rescue.target.fdr = 0.01,
  muttype = c("snv", "indel")
)
```

## Arguments

- object:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object with called mutations. Its `gatk` table is modified by
  reference. `summary.SCAN2` objects are not supported.

- artifact.sig:

  Artifact signature: a probability vector over the SBS96 (SNV) or ID83
  (indel) channels, named like the levels of
  [`sbs96()`](https://jluquette.github.io/r-scan2/reference/sbs96.md) or
  [`id83()`](https://jluquette.github.io/r-scan2/reference/sbs96.md),
  e.g. the `snv.artifact.signature.v3` data set.

- true.sig:

  Signature of true mutations, in the same format, e.g.
  `as_spectrum(sbs96(mutsigs))` of high quality calls.

- target.fdr:

  Target FDR used to find candidates; by default the one used for
  calling.

- rescue.target.fdr:

  FDR cutoff applied to `rescue.fdr`.

- muttype:

  `"snv"` or `"indel"`.

## Value

A list: `rescue.target.fdr`, `sig.homogeneity.test` (p-value), `postp`
(per-channel log10 artifact/true ratio), `test.spectrum` (the
candidates' spectrum), `true.sig`, `artifact.sig`, `nmuts` (number of
candidates), `weight.true`, `weight.artifact` and `relative.error` of
the fit.
[`mutsig_rescue()`](https://jluquette.github.io/r-scan2/reference/mutsig_rescue.md)
stores it in `object@mutsig.rescue[[muttype]]`.

## Details

The candidates are the sites from
[`reduce_table()`](https://jluquette.github.io/r-scan2/reference/reduce_table.md)
whose filter reason is exactly `pre.amplification.artifact`. Their
spectrum is fit as a mix of `true.sig` and `artifact.sig` by
[`get_sig_score()`](https://jluquette.github.io/r-scan2/reference/get_sig_score.md),
which gives each channel a log10 ratio of artifact to true probability.
For each candidate, `rweight = 10^-ratio` of its channel, and the FDR is
recomputed as
`rescue.fdr = lysis.pv / (lysis.pv + lysis.beta * rweight * nt/na)`.
Candidates not already passing with `rescue.fdr <= rescue.target.fdr`
are rescued.

The columns `rescue.candidate`, `rweight`, `rescue.fdr` and `rescue` of
`object@gatk` are updated by reference: since the table can be 2.5-3 GB,
it is not copied. Finally the signature homogeneity test
([`sig_homogeneity_test()`](https://jluquette.github.io/r-scan2/reference/sig_homogeneity_test.md))
of the cell's passing calls against `true.sig` is run.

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
[`reduce_table()`](https://jluquette.github.io/r-scan2/reference/reduce_table.md),
[`sbs96()`](https://jluquette.github.io/r-scan2/reference/sbs96.md),
[`sig_homogeneity_test()`](https://jluquette.github.io/r-scan2/reference/sig_homogeneity_test.md)

## Examples

``` r
x <- example_scan2()
utils::data(snv.artifact.signature.v3, package="scan2")
# A flat true signature, for illustration only
flat <- as_spectrum(sbs96(levels(sbs96(character(0)))))
y <- data.table::copy(x)   # rescue modifies the table by reference
r <- mutsig_rescue_one(y, artifact.sig=snv.artifact.signature.v3,
    true.sig=flat, muttype="snv")
r$nmuts
#> [1] 0
table(y@gatk$rescue)
#> 
#> FALSE 
#>  2450 
```
