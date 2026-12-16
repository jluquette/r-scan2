# Count mutation signature channels into a spectrum

Tabulates a factor of mutation signature channels into a spectrum of
counts or fractions. A thin wrapper around
[`base::table()`](https://rdrr.io/r/base/table.html) that makes
normalizing spectra easier.

## Usage

``` r
as_spectrum(x, eps = 0, fraction = TRUE)
```

## Arguments

- x:

  A factor of channels, from
  [`sbs96()`](https://jluquette.github.io/r-scan2/reference/sbs96.md) or
  [`id83()`](https://jluquette.github.io/r-scan2/reference/sbs96.md). A
  character vector also works, but then only the channels present are
  counted.

- eps:

  Count added to every channel before conversion to fractions. Ignored
  when `fraction=FALSE`.

- fraction:

  If `TRUE`, return fractions that sum to 1 instead of counts.

## Value

A [base::table](https://rdrr.io/r/base/table.html) with one entry per
channel. With `fraction=TRUE` and an empty `x`, the counts (all 0) are
returned unchanged, to avoid dividing by 0.

## Details

Because `x` is a factor (from
[`sbs96()`](https://jluquette.github.io/r-scan2/reference/sbs96.md) or
[`id83()`](https://jluquette.github.io/r-scan2/reference/sbs96.md)),
every channel is reported, including channels with no mutations. With
`fraction=TRUE`, `eps` is added to every channel before dividing by the
total, so that no channel has probability 0.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other mutation signatures and signature-based rescue:
[`artifact_signatures`](https://jluquette.github.io/r-scan2/reference/artifact_signatures.md),
[`compute_filter_reasons()`](https://jluquette.github.io/r-scan2/reference/compute_filter_reasons.md),
[`get_high_quality_mutations()`](https://jluquette.github.io/r-scan2/reference/get_high_quality_mutations.md),
[`get_sig_score()`](https://jluquette.github.io/r-scan2/reference/get_sig_score.md),
[`mutsig_rescue_one()`](https://jluquette.github.io/r-scan2/reference/mutsig_rescue_one.md),
[`reduce_table()`](https://jluquette.github.io/r-scan2/reference/reduce_table.md),
[`sbs96()`](https://jluquette.github.io/r-scan2/reference/sbs96.md),
[`sig_homogeneity_test()`](https://jluquette.github.io/r-scan2/reference/sig_homogeneity_test.md)

## Examples

``` r
f <- sbs96(c("TCG:C>T", "ACA:C>A", "TCG:C>T"))
sp <- as_spectrum(f, fraction=FALSE)
sp[sp > 0]
#> x
#> ACA:C>A TCG:C>T 
#>       1       2 
sum(as_spectrum(f, eps=0.1))
#> [1] 1
head(as_spectrum(f, eps=0.1))
#> x
#>     ACA:C>A     ACC:C>A     ACG:C>A     ACT:C>A     CCA:C>A     CCC:C>A 
#> 0.087301587 0.007936508 0.007936508 0.007936508 0.007936508 0.007936508 
```
