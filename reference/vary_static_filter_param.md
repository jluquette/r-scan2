# Sweep a static filter parameter

Recomputes the calls and mutation burden of a
[SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
object for each value of one static filter parameter (applied to both
SNVs and indels) and collects the results. Use it to see how a parameter
affects the call set.

## Usage

``` r
vary_static_filter_param(
  object,
  param.name,
  param.values,
  new.params = list(),
  make.copy = TRUE,
  progress = TRUE,
  inner.function = NULL
)
```

## Arguments

- object:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object.

- param.name:

  Name of the static filter parameter, e.g. `"min.sc.dp"`.

- param.values:

  Values to try.

- new.params:

  Named list of parameter values set by outer loops.

- make.copy:

  If `TRUE`, copy the object before changing it.

- progress:

  If `TRUE`, report progress with progressr.

- inner.function:

  `NULL`, or a function for a nested sweep, see Details.

## Value

A list of two
[data.table::data.table](https://rdrr.io/pkg/data.table/man/data.table.html)s,
`metrics` and `calls`, with the results for all values stacked (see
[`vary_get_metrics()`](https://jluquette.github.io/r-scan2/reference/vary_get_metrics.md)).

## Details

For each value,
[`update_static_filter_params()`](https://jluquette.github.io/r-scan2/reference/update_static_filter_params.md)
is run and the results are summarized with
[`vary_get_metrics()`](https://jluquette.github.io/r-scan2/reference/vary_get_metrics.md)
and
[`vary_get_calls()`](https://jluquette.github.io/r-scan2/reference/vary_get_metrics.md).
Sweeps of several parameters can be nested with `inner.function`: a
function `function(object, new.params)` that returns
`list(metrics, calls)`, e.g. another `vary_static_filter_param()` call,
or
[`vary_target_fdr()`](https://jluquette.github.io/r-scan2/reference/vary_target_fdr.md).
Only the innermost call should update the object; the parameter values
of outer loops are passed down in `new.params` and added as columns
automatically. This works for a few parameters but does not scale well.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other parameter sweeps:
[`vary_get_metrics()`](https://jluquette.github.io/r-scan2/reference/vary_get_metrics.md),
[`vary_target_fdr()`](https://jluquette.github.io/r-scan2/reference/vary_target_fdr.md)

## Examples

``` r
x <- example_scan2()
# copy() so that the example object is not modified
v <- vary_static_filter_param(data.table::copy(x), "min.sc.dp", c(6, 10),
    progress=FALSE)
#>     (snv) updating min.sc.dp: 6 -> 6
#>     (indel) updating min.sc.dp: 6 -> 6
#>     voiding N_T/N_A FDR prior calculations
#> estimating bounds on number of true mutations in candidate set (seed=0)..
#> fcontrol: dp=6, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=7, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=8, max.s=1 (1), n.subpops=1, min=0, max=0
#> fcontrol: dp=9, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=10, max.s=2 (2), n.subpops=2, min=0, max=1
#> fcontrol: dp=11, max.s=4 (4), n.subpops=4, min=0, max=0
#> fcontrol: dp=12, max.s=2 (2), n.subpops=2, min=0, max=0
#> fcontrol: dp=13, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=14, max.s=1 (1), n.subpops=1, min=0, max=0
#> fcontrol: dp=15, max.s=2 (2), n.subpops=2, min=0, max=0
#> fcontrol: dp=16, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=17, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=18, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=19, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=20, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=21, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=22, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=23, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=24, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=25, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=26, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=27, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=28, max.s=1 (1), n.subpops=1, min=0, max=0
#> fcontrol: dp=29, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=30, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=31, max.s=1 (1), n.subpops=1, min=0, max=0
#> fcontrol: dp=32, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=33, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=34, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=35, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=36, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=37, max.s=1 (1), n.subpops=1, min=0, max=0
#> fcontrol: dp=38, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=39, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=40, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=41, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=42, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=43, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=44, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=45, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=46, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=47, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=48, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=49, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=50, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=51, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=52, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=53, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=54, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=55, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=56, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=57, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=58, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=59, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=60, max.s=1 (1), n.subpops=1, min=0, max=0
#> fcontrol: dp=61, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=62, max.s=1 (1), n.subpops=1, min=0, max=0
#> fcontrol: dp=77, max.s=0 (0), n.subpops=0, min=0, max=0
#>         profiled hSNP and candidate VAFs at depths 0 .. 62
#>         estimated callable mutation burden range (0, 1)
#>           -> using MAXIMUM burden
#>         creating true (N_T) and artifact (N_A) count tables based on mutations expected to exist in candidate set..
#> estimating bounds on number of true mutations in candidate set (seed=0)..
#> fcontrol: dp=6, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=7, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=8, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=9, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=10, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=11, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=12, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=13, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=14, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=15, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=16, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=17, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=18, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=19, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=20, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=23, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=24, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=25, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=26, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=27, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=28, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=29, max.s=1 (1), n.subpops=1, min=0, max=0
#> fcontrol: dp=30, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=31, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=32, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=33, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=34, max.s=1 (1), n.subpops=1, min=0, max=0
#> fcontrol: dp=36, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=37, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=39, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=43, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=68, max.s=3 (3), n.subpops=3, min=0, max=0
#>         profiled hSNP and candidate VAFs at depths 0 .. 43
#>         estimated callable mutation burden range (0, 0)
#>           -> using MAXIMUM burden
#>         creating true (N_T) and artifact (N_A) count tables based on mutations expected to exist in candidate set..
#>     voiding per-locus FDR calculations
#>     recalling all mutations
#>     recalling all mutations
#> Warning: only 56 resampled germline sites were detected; aborting genome-wide extrapolation. Typical whole-genome experiments include ~10-100,000 germline sites
#> Warning: only 48 resampled germline sites were detected; aborting genome-wide extrapolation. Typical whole-genome experiments include ~10-100,000 germline sites
#>     voiding spatial sensitivity estimates
#>     (snv) updating min.sc.dp: 6 -> 10
#>     (indel) updating min.sc.dp: 6 -> 10
#>     voiding N_T/N_A FDR prior calculations
#> estimating bounds on number of true mutations in candidate set (seed=0)..
#> fcontrol: dp=10, max.s=2 (2), n.subpops=2, min=0, max=1
#> fcontrol: dp=11, max.s=4 (4), n.subpops=4, min=0, max=0
#> fcontrol: dp=12, max.s=2 (2), n.subpops=2, min=0, max=0
#> fcontrol: dp=13, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=14, max.s=1 (1), n.subpops=1, min=0, max=0
#> fcontrol: dp=15, max.s=2 (2), n.subpops=2, min=0, max=0
#> fcontrol: dp=16, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=17, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=18, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=19, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=20, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=21, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=22, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=23, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=24, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=25, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=26, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=27, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=28, max.s=1 (1), n.subpops=1, min=0, max=0
#> fcontrol: dp=29, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=30, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=31, max.s=1 (1), n.subpops=1, min=0, max=0
#> fcontrol: dp=32, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=33, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=34, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=35, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=36, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=37, max.s=1 (1), n.subpops=1, min=0, max=0
#> fcontrol: dp=38, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=39, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=40, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=41, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=42, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=43, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=44, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=45, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=46, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=47, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=48, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=49, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=50, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=51, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=52, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=53, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=54, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=55, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=56, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=57, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=58, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=59, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=60, max.s=1 (1), n.subpops=1, min=0, max=0
#> fcontrol: dp=61, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=62, max.s=1 (1), n.subpops=1, min=0, max=0
#> fcontrol: dp=63, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=64, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=77, max.s=0 (0), n.subpops=0, min=0, max=0
#>         profiled hSNP and candidate VAFs at depths 0 .. 64
#>         estimated callable mutation burden range (0, 1)
#>           -> using MAXIMUM burden
#>         creating true (N_T) and artifact (N_A) count tables based on mutations expected to exist in candidate set..
#> estimating bounds on number of true mutations in candidate set (seed=0)..
#> fcontrol: dp=10, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=11, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=12, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=13, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=14, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=15, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=16, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=17, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=18, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=19, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=20, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=23, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=24, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=25, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=26, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=27, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=28, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=29, max.s=1 (1), n.subpops=1, min=0, max=0
#> fcontrol: dp=30, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=31, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=32, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=33, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=34, max.s=1 (1), n.subpops=1, min=0, max=0
#> fcontrol: dp=36, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=37, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=39, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=43, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=44, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=45, max.s=0 (0), n.subpops=0, min=0, max=0
#> fcontrol: dp=68, max.s=3 (3), n.subpops=3, min=0, max=0
#>         profiled hSNP and candidate VAFs at depths 0 .. 45
#>         estimated callable mutation burden range (0, 0)
#>           -> using MAXIMUM burden
#>         creating true (N_T) and artifact (N_A) count tables based on mutations expected to exist in candidate set..
#>     voiding per-locus FDR calculations
#>     recalling all mutations
#>     recalling all mutations
#> Warning: only 56 resampled germline sites were detected; aborting genome-wide extrapolation. Typical whole-genome experiments include ~10-100,000 germline sites
#> Warning: only 48 resampled germline sites were detected; aborting genome-wide extrapolation. Typical whole-genome experiments include ~10-100,000 germline sites
#>     voiding spatial sensitivity estimates
v$metrics[, .(min.sc.dp, muttype, n.pass)]
#>    min.sc.dp muttype n.pass
#>        <num>  <char>  <int>
#> 1:         6     snv      0
#> 2:         6   indel      0
#> 3:        10     snv      0
#> 4:        10   indel      0
```
