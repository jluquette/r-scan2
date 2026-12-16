# Summarize calls and burden over a grid of calling parameters

Records the calls and mutation burden of a
[SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
object, and recomputes them for every combination of a grid of static
filter parameters and target FDRs. This shows whether the chosen target
FDR is good and whether the burden estimate is stable, and whether
requiring no alt reads in the bulk limits somatic discovery. It fills
the `call.mutations.and.mutburden` slot of a
[summary.SCAN2](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)
object.

## Usage

``` r
summarize_call_mutations_and_mutburden(
  object,
  params.to.test = list(min.sc.dp = sort(c(max(object@static.filter.params$snv$min.sc.dp,
    object@static.filter.params$indel$min.sc.dp),
    unique(as.integer(seq(min(object@static.filter.params$snv$min.sc.dp,
    object@static.filter.params$indel$min.sc.dp), quantile(object@gatk[training.site ==
    TRUE]$dp, probs = 0.75), length.out = 4))))), max.bulk.alt = c(0:3)),
  target.fdrs = 10^seq(-5, 0, length.out = 20),
  preserve.object = TRUE,
  quiet = FALSE
)
```

## Arguments

- object:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object with called mutations.

- params.to.test:

  Named list of static filter parameters (names as in
  [`parse_static_filter_params()`](https://jluquette.github.io/r-scan2/reference/parse_static_filter_params.md))
  and the values to try. All combinations are tested.

- target.fdrs:

  Target FDRs to try for each combination.

- preserve.object:

  If `TRUE`, work on a copy so that `object` is not changed. If `FALSE`,
  `object`'s calls and parameters are overwritten; use only when
  `object` is also saved on disk.

- quiet:

  If `TRUE`, print no progress messages.

## Value

A list. If mutations were called: `suppress.shared.indels` and
`suppress.all.indels` (see
[`call_mutations()`](https://jluquette.github.io/r-scan2/reference/call_mutations.md)),
`mutburden` (the object's own burden), `selected.target.fdr`, and
`metrics` and `calls`,
[data.table::data.table](https://rdrr.io/pkg/data.table/man/data.table.html)s
stacking the
[`vary_target_fdr()`](https://jluquette.github.io/r-scan2/reference/vary_target_fdr.md)
results for all combinations, with the tested parameters as the first
columns. Otherwise these elements are `NULL`.

## Details

For each combination of `params.to.test`, the static filter parameters
of both SNVs and indels are changed by
[`update_static_filter_params()`](https://jluquette.github.io/r-scan2/reference/update_static_filter_params.md),
which reruns the steps that depend on them; then
[`vary_target_fdr()`](https://jluquette.github.io/r-scan2/reference/vary_target_fdr.md)
recalls mutations and recomputes the burden at each of `target.fdrs`.
The target FDR is varied separately because it does not change the
candidate set, so the FDR estimates need not be recomputed.

The default grid is `max.bulk.alt` 0 to 3 times four or five values of
`min.sc.dp`: the larger of the SNV and indel settings, and evenly spaced
values from the smaller one up to the 75th percentile of depth at
training sites. Both SNV and indel cutoffs are included so that both
have a summary. Allowing bulk alt reads also relaxes the bulk genotype
requirement from 0/0 to 0/0 or 0/1.

With default values this takes about 40 minutes for a ~30X human cell,
and the result needs a few MB for a cell with ~550 calls, growing about
linearly with the number of calls. With `preserve.object=TRUE` a copy of
`object` is made, which takes 2-3 times the memory of the object.
Progress is reported with progressr, if handlers are set.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other summary objects:
[`approxify()`](https://jluquette.github.io/r-scan2/reference/approxify.md),
[`compress_dt()`](https://jluquette.github.io/r-scan2/reference/compress_dt.md),
[`compress_spatial_sens()`](https://jluquette.github.io/r-scan2/reference/compress_spatial_sens.md),
[`filter_gatk_potentially_shared()`](https://jluquette.github.io/r-scan2/reference/summarize_gatk.md),
[`load_summary()`](https://jluquette.github.io/r-scan2/reference/load_summary.md),
[`quantize_raw1()`](https://jluquette.github.io/r-scan2/reference/quantize_raw1.md),
[`summary,SCAN2-method`](https://jluquette.github.io/r-scan2/reference/make_summary_scan2.md),
[`summary.SCAN2-class`](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)

## Examples

``` r
x <- example_scan2()
# A small grid; the tiny example data give NA burdens with warnings
r <- suppressWarnings(summarize_call_mutations_and_mutburden(x,
    params.to.test=list(min.sc.dp=6, max.bulk.alt=0:1),
    target.fdrs=c(0.01, 0.1), quiet=TRUE))
r$metrics[, .(min.sc.dp, max.bulk.alt, target.fdr, muttype, n.pass, burden)]
#>    min.sc.dp max.bulk.alt target.fdr muttype n.pass burden
#>        <num>        <int>      <num>  <char>  <int>  <num>
#> 1:         6            0       0.01     snv      0     NA
#> 2:         6            0       0.01   indel      0     NA
#> 3:         6            0       0.10     snv      0     NA
#> 4:         6            0       0.10   indel      0     NA
#> 5:         6            1       0.01     snv      0     NA
#> 6:         6            1       0.01   indel      0     NA
#> 7:         6            1       0.10     snv      0     NA
#> 8:         6            1       0.10   indel      0     NA
```
