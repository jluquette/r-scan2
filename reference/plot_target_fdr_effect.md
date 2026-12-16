# Plot how the target FDR changes the calls

Shows what would happen if the `--target-fdr` parameter, which sets
SCAN2's trade-off between sensitivity and specificity, were changed. Use
it to judge whether the chosen target FDR is reasonable.

## Usage

``` r
plot_target_fdr_effect(object, muttype = c("snv", "indel"))

# S4 method for class 'SCAN2'
plot_target_fdr_effect(object, muttype = c("snv", "indel"))

# S4 method for class 'summary.SCAN2'
plot_target_fdr_effect(object, muttype = c("snv", "indel"))

helper_plot_target_fdr_effect(tab, selected.target.fdr)

helper_plot_ideal_fdr_interpretation(tab, selected.target.fdr)
```

## Arguments

- object:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  or
  [summary.SCAN2](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)
  object with mutations called.

- muttype:

  `"snv"` or `"indel"`.

- tab:

  Rows of the `metrics` table from
  [`summarize_call_mutations_and_mutburden()`](https://jluquette.github.io/r-scan2/reference/summarize_call_mutations_and_mutburden.md)
  for one mutation type, with columns `target.fdr`, `n.pass`,
  `n.resampled.training.pass` and `total.resampled`.

- selected.target.fdr:

  Target FDR to mark with a dashed line.

## Value

Called to draw a plot; the return value is not meaningful.

## Details

The top panel shows the number of VAF-based calls at each target FDR. It
never decreases; more calls likely means more false positives. The
bottom panel ("ideal FDR interpretation") shows
`(1 - target.fdr) * calls / germline sensitivity`, where germline
sensitivity is the fraction of resampled germline training sites that
pass. If the target FDR were the true FDR, this would estimate the
number of true mutations and stay flat as the target FDR changes. Where
the curve stops being flat (usually on the right), the target FDR is no
longer a reasonable FDR estimate. The target FDR does not formally
control the FDR. A dashed line marks the target FDR used for the calls.

The metrics come from
[`summarize_call_mutations_and_mutburden()`](https://jluquette.github.io/r-scan2/reference/summarize_call_mutations_and_mutburden.md).
For a
[SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
object they are computed on the fly, which repeats mutation calling over
a grid of parameters and is slow (about 40 minutes on 30x data); a
[summary.SCAN2](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)
object stores them. The table holds every combination of the tested
`min.sc.dp` and `max.bulk.alt` values, and the plots draw all rows for
the mutation type without separating these combinations.

`helper_plot_target_fdr_effect()` draws both panels from a metrics
table; `helper_plot_ideal_fdr_interpretation()` draws only the bottom
one.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

[`plot_mutburden()`](https://jluquette.github.io/r-scan2/reference/plot_mutburden.md)
for the effect on the mutation burden.

Other plotting:
[`plot_ab()`](https://jluquette.github.io/r-scan2/reference/plot_ab.md),
[`plot_ab_distn()`](https://jluquette.github.io/r-scan2/reference/plot_ab_distn.md),
[`plot_abmodel_cov()`](https://jluquette.github.io/r-scan2/reference/plot_abmodel_cov.md),
[`plot_binned_counts()`](https://jluquette.github.io/r-scan2/reference/plot_binned_counts.md),
[`plot_depth_profile()`](https://jluquette.github.io/r-scan2/reference/plot_depth_profile.md),
[`plot_dp_distn()`](https://jluquette.github.io/r-scan2/reference/plot_dp_distn.md),
[`plot_gc_bias()`](https://jluquette.github.io/r-scan2/reference/plot_gc_bias.md),
[`plot_gp_confidence()`](https://jluquette.github.io/r-scan2/reference/plot_gp_confidence.md),
[`plot_mapd()`](https://jluquette.github.io/r-scan2/reference/plot_mapd.md),
[`plot_mutburden()`](https://jluquette.github.io/r-scan2/reference/plot_mutburden.md),
[`plot_mutsig_rescue()`](https://jluquette.github.io/r-scan2/reference/plot_mutsig_rescue.md),
[`plot_region()`](https://jluquette.github.io/r-scan2/reference/plot_region.md),
[`plot_sbs96()`](https://jluquette.github.io/r-scan2/reference/plot_sbs96.md),
[`plot_sensitivity()`](https://jluquette.github.io/r-scan2/reference/plot_sensitivity.md),
[`plot_sensitivity_covs()`](https://jluquette.github.io/r-scan2/reference/plot_sensitivity_covs.md),
[`plot_shared()`](https://jluquette.github.io/r-scan2/reference/plot_shared.md)

## Examples

``` r
s <- example_scan2(summary=TRUE)
plot_target_fdr_effect(s, muttype="snv")

if (FALSE) { # \dontrun{
# Slow: recomputes calls over a grid of parameters
plot_target_fdr_effect(example_scan2())
} # }
```
