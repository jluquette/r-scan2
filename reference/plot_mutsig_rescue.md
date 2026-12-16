# Plot an overview of mutation signature-based rescue

Summarizes signature-based rescue (see
[`mutsig_rescue()`](https://jluquette.github.io/r-scan2/reference/mutsig_rescue.md))
in one figure: the spectra of VAF-based calls, rescued calls and
rejected rescue candidates, the true-mutation and artifact spectra used
by the rescue, and a scatter of rescued and rejected counts against
passing counts per cell (with the diagonal). The cell name, or the
number of cells for a list, is printed on top.

## Usage

``` r
plot_mutsig_rescue(x, muttype = c("snv", "indel"))

# S4 method for class 'SCAN2'
plot_mutsig_rescue(x, muttype = c("snv", "indel"))

# S4 method for class 'summary.SCAN2'
plot_mutsig_rescue(x, muttype = c("snv", "indel"))

# S4 method for class 'list'
plot_mutsig_rescue(x, muttype = c("snv", "indel"))

helper_plot_mutsig_rescue(x, mutsig.rescue, muttype = c("snv", "indel"))
```

## Arguments

- x:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  or
  [summary.SCAN2](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)
  object, or a non-empty list whose elements are all `SCAN2` or all
  `summary.SCAN2` objects, with signature-based rescue applied.

- muttype:

  `"snv"` or `"indel"`.

- mutsig.rescue:

  One element of the `mutsig.rescue` slot, with `true.sig` and
  `artifact.sig` spectra.

## Value

Called to draw a plot; the return value is not meaningful.

## Details

Spectra are SBS96 for `muttype="snv"` and ID83 for `"indel"`, drawn with
[`plot_sbs96()`](https://jluquette.github.io/r-scan2/reference/plot_sbs96.md)
or
[`plot_id83()`](https://jluquette.github.io/r-scan2/reference/plot_sbs96.md).
For a list, the true and artifact spectra are taken from the first
object, assuming all cells were rescued together in one batch.

Rescue must have been run on the objects; otherwise the plot fails.
`helper_plot_mutsig_rescue()` draws the figure from objects and one
rescue result.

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
[`plot_mutburden()`](https://jluquette.github.io/r-scan2/reference/plot_mutburden.md),
[`plot_region()`](https://jluquette.github.io/r-scan2/reference/plot_region.md),
[`plot_sbs96()`](https://jluquette.github.io/r-scan2/reference/plot_sbs96.md),
[`plot_sensitivity()`](https://jluquette.github.io/r-scan2/reference/plot_sensitivity.md),
[`plot_sensitivity_covs()`](https://jluquette.github.io/r-scan2/reference/plot_sensitivity_covs.md),
[`plot_shared()`](https://jluquette.github.io/r-scan2/reference/plot_shared.md),
[`plot_target_fdr_effect()`](https://jluquette.github.io/r-scan2/reference/plot_target_fdr_effect.md)

## Examples

``` r
if (FALSE) { # \dontrun{
# Needs objects processed by mutsig_rescue(); the example object is not
plot_mutsig_rescue(rescued.summary, muttype="snv")
plot_mutsig_rescue(list.of.rescued.summaries, muttype="indel")
} # }
```
