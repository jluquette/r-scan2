# Sweep the target FDR

Recalls mutations and recomputes the mutation burden of a
[SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
object at several target FDRs and collects the results. Use it to see
how `--target-fdr` would change the calls and burden. Only the summaries
are kept, since storing a full object per value is not feasible.

## Usage

``` r
vary_target_fdr(
  object,
  target.fdrs,
  selected.target.fdr = object@call.mutations$target.fdr,
  make.copy = TRUE,
  progress = TRUE
)
```

## Arguments

- object:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object with called mutations.

- target.fdrs:

  Target FDRs to try.

- selected.target.fdr:

  The object's own target FDR, added to `target.fdrs`.

- make.copy:

  Ignored; kept for compatibility. The object is never changed.

- progress:

  If `TRUE`, report progress with progressr.

## Value

A list of two
[data.table::data.table](https://rdrr.io/pkg/data.table/man/data.table.html)s,
`metrics` and `calls`, with one block per target FDR (in increasing
order) and a first column `target.fdr` (see
[`vary_get_metrics()`](https://jluquette.github.io/r-scan2/reference/vary_get_metrics.md)).

## Details

Unlike static filter parameters, the target FDR does not change the FDR
estimates. The results are those of
[`call_mutations()`](https://jluquette.github.io/r-scan2/reference/call_mutations.md)
followed by
[`compute_mutburden()`](https://jluquette.github.io/r-scan2/reference/compute_mutburden.md)
at each target FDR, but the work that does not depend on the target FDR
is done once: the sites that can pass are sorted by their larger FDR, so
the calls at each target FDR are a prefix of that order. The target FDR
used for the object is always included. The object is not changed.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other parameter sweeps:
[`vary_get_metrics()`](https://jluquette.github.io/r-scan2/reference/vary_get_metrics.md),
[`vary_static_filter_param()`](https://jluquette.github.io/r-scan2/reference/vary_static_filter_param.md)

## Examples

``` r
x <- example_scan2()
v <- vary_target_fdr(x, target.fdrs=c(0.05, 0.1), progress=FALSE)
#> Warning: only 56 resampled germline sites were detected; aborting genome-wide extrapolation. Typical whole-genome experiments include ~10-100,000 germline sites
#> Warning: only 48 resampled germline sites were detected; aborting genome-wide extrapolation. Typical whole-genome experiments include ~10-100,000 germline sites
#> Warning: only 56 resampled germline sites were detected; aborting genome-wide extrapolation. Typical whole-genome experiments include ~10-100,000 germline sites
#> Warning: only 48 resampled germline sites were detected; aborting genome-wide extrapolation. Typical whole-genome experiments include ~10-100,000 germline sites
#> Warning: only 56 resampled germline sites were detected; aborting genome-wide extrapolation. Typical whole-genome experiments include ~10-100,000 germline sites
#> Warning: only 48 resampled germline sites were detected; aborting genome-wide extrapolation. Typical whole-genome experiments include ~10-100,000 germline sites
v$metrics[, .(target.fdr, muttype, n.pass, burden)]
#>    target.fdr muttype n.pass burden
#>         <num>  <char>  <int>  <num>
#> 1:       0.01     snv      0     NA
#> 2:       0.01   indel      0     NA
#> 3:       0.05     snv      0     NA
#> 4:       0.05   indel      0     NA
#> 5:       0.10     snv      0     NA
#> 6:       0.10   indel      0     NA
```
