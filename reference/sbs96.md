# Mutation signature channel factors (SBS96 and ID83)

`sbs96()` and `id83()` turn mutation signature channel names into an
ordered factor with all 96 SNV or 83 indel channels as levels, in the
standard COSMIC plotting order. Tabulating such a factor counts every
channel, including empty ones. `is_sbs96()` and `is_id83()` test whether
a vector of channel names is exactly the full channel list in that
order.

## Usage

``` r
sbs96(x, colname)

is_sbs96(x, reference = levels(sbs96(c())))

id83(x)

is_id83(x, reference = levels(id83(c())))
```

## Arguments

- x:

  For `sbs96()` and `id83()`: a character vector of channel names. For
  `is_sbs96()` and `is_id83()`: a character vector to test, usually the
  row names of a spectrum matrix.

- colname:

  Unused.

- reference:

  The channel list to compare to; the default is the full SBS96 or ID83
  list.

## Value

`sbs96()` and `id83()`: an ordered factor with 96 or 83 levels.
`is_sbs96()` and `is_id83()`: `TRUE` or `FALSE`; `FALSE` when the length
differs from the channel list.

## Details

SBS96 channels are written `NNN:R>A`: the trinucleotide context, then
the reference and alternate base of the middle (pyrimidine) base, e.g.
`"TCG:C>T"`. ID83 channels are written `size:type:base:repeat`, e.g.
`"1:Del:C:0"`, `"2:Ins:R:1"` or `"3:Del:M:2"` (deletion with
microhomology), following SigProfiler's ID83 naming. The channel names
are the ones stored in the `mutsig` column of SCAN2 tables. Names that
are not channels become `NA`.

Call `sbs96(c())` or `id83(c())` to get an empty factor whose levels are
the channel list.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

[`as_spectrum()`](https://jluquette.github.io/r-scan2/reference/as_spectrum.md)
to count channels;
[`plot_sbs96()`](https://jluquette.github.io/r-scan2/reference/plot_sbs96.md)
to plot them.

Other mutation signatures and signature-based rescue:
[`artifact_signatures`](https://jluquette.github.io/r-scan2/reference/artifact_signatures.md),
[`as_spectrum()`](https://jluquette.github.io/r-scan2/reference/as_spectrum.md),
[`compute_filter_reasons()`](https://jluquette.github.io/r-scan2/reference/compute_filter_reasons.md),
[`get_high_quality_mutations()`](https://jluquette.github.io/r-scan2/reference/get_high_quality_mutations.md),
[`get_sig_score()`](https://jluquette.github.io/r-scan2/reference/get_sig_score.md),
[`mutsig_rescue_one()`](https://jluquette.github.io/r-scan2/reference/mutsig_rescue_one.md),
[`reduce_table()`](https://jluquette.github.io/r-scan2/reference/reduce_table.md),
[`sig_homogeneity_test()`](https://jluquette.github.io/r-scan2/reference/sig_homogeneity_test.md)

## Examples

``` r
f <- sbs96(c("TCG:C>T", "ACA:C>A", "TCG:C>T"))
nlevels(f)
#> [1] 96
head(levels(f))
#> [1] "ACA:C>A" "ACC:C>A" "ACG:C>A" "ACT:C>A" "CCA:C>A" "CCC:C>A"
table(f)[c("ACA:C>A", "TCG:C>T")]
#> f
#> ACA:C>A TCG:C>T 
#>       1       2 
head(levels(id83(c())))
#> [1] "1:Del:C:0" "1:Del:C:1" "1:Del:C:2" "1:Del:C:3" "1:Del:C:4" "1:Del:C:5"
is_sbs96(levels(sbs96(c())))
#> [1] TRUE
is_id83(levels(sbs96(c())))
#> [1] FALSE
```
