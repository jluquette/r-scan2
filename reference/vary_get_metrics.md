# Call counts and burden of a parameter setting

Small summaries of a
[SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
object's calls, tagged with the value of a parameter, for parameter
sweeps. `vary_get_metrics()` reports the number of calls and the
mutation burden; `vary_get_calls()` lists the calls as row numbers of
the `gatk` table, which takes far less memory than the rows themselves.

## Usage

``` r
vary_get_metrics(object, param.name, param.value)

vary_get_calls(object, param.name, param.value)
```

## Arguments

- object:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object with called mutations and a mutation burden.

- param.name:

  Name of the parameter, used as the first column name.

- param.value:

  Value of the parameter, stored in that column.

## Value

A
[data.table::data.table](https://rdrr.io/pkg/data.table/man/data.table.html).
`vary_get_metrics()`: one row each for SNVs and indels, with `n.pass`,
`n.resampled.training.pass`, `total.resampled` and the middle (second)
row of the autosomal mutation burden table, plus that row of each sex
chromosome table with the chromosome name appended to the column names.
`vary_get_calls()`: column `gatk.idx`, the row numbers of passing sites
in `object@gatk`; with no calls, a single row with `gatk.idx = NA`.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other parameter sweeps:
[`vary_static_filter_param()`](https://jluquette.github.io/r-scan2/reference/vary_static_filter_param.md),
[`vary_target_fdr()`](https://jluquette.github.io/r-scan2/reference/vary_target_fdr.md)

## Examples

``` r
x <- example_scan2()
vary_get_metrics(x, "target.fdr", 0.01)
#>    target.fdr muttype n.pass n.resampled.training.pass total.resampled ncalls
#>         <num>  <char>  <int>                     <int>           <int> <lgcl>
#> 1:       0.01     snv      0                        10              56     NA
#> 2:       0.01   indel      0                         0              48     NA
#>    callable.sens callable.bp callable.burden copy.number rate.per.gb burden
#>           <lgcl>      <lgcl>           <num>       <num>       <num>  <num>
#> 1:            NA          NA              NA           2          NA     NA
#> 2:            NA          NA              NA           2          NA     NA
#>    somatic.sens unsupported.filters                           reason
#>           <num>              <lgcl>                           <char>
#> 1:           NA               FALSE insufficient germline sites (56)
#> 2:           NA               FALSE insufficient germline sites (48)
vary_get_calls(x, "target.fdr", 0.01)
#>    target.fdr gatk.idx
#>         <num>    <int>
#> 1:       0.01       NA
```
