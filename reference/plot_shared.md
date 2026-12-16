# Plot mutations shared between cells

Draws an UpSet plot of somatic mutations found in more than one cell:
each bar counts the sites shared by one combination of cells. Use it to
spot clonal mutations or cross-contamination. "Shared" needs several
cells, so there is only a method for lists.

## Usage

``` r
plot_shared(
  x,
  muttype = c("both", "snv", "indel"),
  method = c("calls", "classifier")
)

# S4 method for class 'list'
plot_shared(
  x,
  muttype = c("both", "snv", "indel"),
  method = c("calls", "classifier")
)

helper_plot_shared(tab, max.intersects = 100)
```

## Arguments

- x:

  A non-empty list whose elements are all
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  or all
  [summary.SCAN2](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)
  objects.

- muttype:

  `"both"`, `"snv"` or `"indel"`.

- method:

  `"calls"` or `"classifier"`: how sharing is determined; see
  [`shared()`](https://jluquette.github.io/r-scan2/reference/shared.md).

- tab:

  A table of shared sites, such as from
  [`shared()`](https://jluquette.github.io/r-scan2/reference/shared.md),
  with columns `chr`, `pos`, `refnt`, `altnt` and `samples` (the cells
  sharing the site, joined by `&`).

- max.intersects:

  Maximum number of cell combinations to show.

## Value

Called to draw a plot. Invisibly returns the table of shared sites
(`tab`).

## Details

Shared sites come from
[`shared()`](https://jluquette.github.io/r-scan2/reference/shared.md); a
site listed on several rows is counted once. Combinations are sorted by
size and only the largest `max.intersects` (100) are shown, with a
warning. If no mutations are shared, an empty plot says so. Uses
[`UpSetR::upset()`](https://rdrr.io/pkg/UpSetR/man/upset.html).

`helper_plot_shared()` plots a table of shared sites.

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
[`plot_mutsig_rescue()`](https://jluquette.github.io/r-scan2/reference/plot_mutsig_rescue.md),
[`plot_region()`](https://jluquette.github.io/r-scan2/reference/plot_region.md),
[`plot_sbs96()`](https://jluquette.github.io/r-scan2/reference/plot_sbs96.md),
[`plot_sensitivity()`](https://jluquette.github.io/r-scan2/reference/plot_sensitivity.md),
[`plot_sensitivity_covs()`](https://jluquette.github.io/r-scan2/reference/plot_sensitivity_covs.md),
[`plot_target_fdr_effect()`](https://jluquette.github.io/r-scan2/reference/plot_target_fdr_effect.md)

## Examples

``` r
s <- example_scan2(summary=TRUE)
plot_shared(list(s, s))   # the example cell shares nothing


# A toy table of shared sites
tab <- data.table::data.table(chr="1", pos=1:4, refnt="A", altnt="C",
    samples=c("cellA&cellB", "cellA&cellB", "cellB&cellC", "cellA&cellB&cellC"))
helper_plot_shared(tab)
#> Warning: `aes_string()` was deprecated in ggplot2 3.0.0.
#> ℹ Please use tidy evaluation idioms with `aes()`.
#> ℹ See also `vignette("ggplot2-in-packages")` for more information.
#> ℹ The deprecated feature was likely used in the UpSetR package.
#>   Please report the issue at <https://github.com/hms-dbmi/UpSetR/issues>.
#> Warning: Using `size` aesthetic for lines was deprecated in ggplot2 3.4.0.
#> ℹ Please use `linewidth` instead.
#> ℹ The deprecated feature was likely used in the UpSetR package.
#>   Please report the issue at <https://github.com/hms-dbmi/UpSetR/issues>.
#> Warning: The `size` argument of `element_line()` is deprecated as of ggplot2 3.4.0.
#> ℹ Please use the `linewidth` argument instead.
#> ℹ The deprecated feature was likely used in the UpSetR package.
#>   Please report the issue at <https://github.com/hms-dbmi/UpSetR/issues>.
```
