# Plot how the target FDR changes the mutation burden

Shows how SCAN2's extrapolated total mutation burden would change if the
`--target-fdr` parameter were changed. A burden that stays stable over a
range of target FDRs is more trustworthy. A dashed line marks the target
FDR used for the calls.

## Usage

``` r
plot_mutburden(object, muttype = c("snv", "indel"))

# S4 method for class 'SCAN2'
plot_mutburden(object, muttype = c("snv", "indel"))

# S4 method for class 'summary.SCAN2'
plot_mutburden(object, muttype = c("snv", "indel"))

helper_plot_mutburden(tab, selected.fdr)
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
  for one mutation type, with columns `target.fdr` and `burden`.

- selected.fdr:

  Target FDR to mark with a dashed line.

## Value

Called to draw a plot; the return value is not meaningful.

## Details

The burdens come from
[`summarize_call_mutations_and_mutburden()`](https://jluquette.github.io/r-scan2/reference/summarize_call_mutations_and_mutburden.md):
on the fly (slow) for a
[SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
object, stored for a
[summary.SCAN2](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)
object. As in
[`plot_target_fdr_effect()`](https://jluquette.github.io/r-scan2/reference/plot_target_fdr_effect.md),
all tested `min.sc.dp` and `max.bulk.alt` combinations are drawn
together. If no burden could be estimated (for example too few germline
sites), the plot stops with an error about `ylim`.

`helper_plot_mutburden()` plots a metrics table.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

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
[`plot_mutsig_rescue()`](https://jluquette.github.io/r-scan2/reference/plot_mutsig_rescue.md),
[`plot_region()`](https://jluquette.github.io/r-scan2/reference/plot_region.md),
[`plot_sbs96()`](https://jluquette.github.io/r-scan2/reference/plot_sbs96.md),
[`plot_sensitivity()`](https://jluquette.github.io/r-scan2/reference/plot_sensitivity.md),
[`plot_sensitivity_covs()`](https://jluquette.github.io/r-scan2/reference/plot_sensitivity_covs.md),
[`plot_shared()`](https://jluquette.github.io/r-scan2/reference/plot_shared.md),
[`plot_target_fdr_effect()`](https://jluquette.github.io/r-scan2/reference/plot_target_fdr_effect.md)

## Examples

``` r
# A toy metrics table
tab <- data.table::data.table(target.fdr=10^seq(-4, -1, length.out=7),
    burden=c(300, 450, 600, 700, 760, 800, 900))
helper_plot_mutburden(tab, selected.fdr=0.01)

if (FALSE) { # \dontrun{
# Needs a summary of a cell with a valid burden; the tiny example has
# too few germline sites to estimate one.
plot_mutburden(my.summary, muttype="snv")
} # }
```
