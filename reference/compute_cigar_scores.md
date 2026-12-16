# Rates of indel and clipping CIGAR operations

Adds the per-site rates of indel (I/D) and clipping (H/S) CIGAR
operations among reads, in the single cell and in the bulk, to a table
of CIGAR operation counts. These rates are the inputs of
[`cigar_emp_score()`](https://jluquette.github.io/r-scan2/reference/cigar_emp_score.md).

## Usage

``` r
compute_cigar_scores(cigar.data)
```

## Arguments

- cigar.data:

  A
  [data.table::data.table](https://rdrr.io/pkg/data.table/man/data.table.html)
  with the count columns `ID.cigars`, `HS.cigars` and `dp.cigars`
  (single cell) and `ID.cigars.bulk`, `HS.cigars.bulk` and
  `dp.cigars.bulk` (bulk), as joined by
  [`add_cigar_data()`](https://jluquette.github.io/r-scan2/reference/add_cigar_data.md).
  Modified by reference.

## Value

`cigar.data`, invisibly, with columns `id.score.y` and `hs.score.y`
(single cell rates) and `id.score.x` and `hs.score.x` (bulk rates)
added. A rate is `NaN` where the depth is 0.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other cigar filters:
[`cigar_emp_score()`](https://jluquette.github.io/r-scan2/reference/cigar_emp_score.md),
[`cigar_get_null_sites()`](https://jluquette.github.io/r-scan2/reference/cigar_get_null_sites.md),
[`read_cigar_data()`](https://jluquette.github.io/r-scan2/reference/read_cigar_data.md)

## Examples

``` r
cd <- data.table::data.table(ID.cigars=c(1, 0), HS.cigars=c(0, 4), dp.cigars=c(30, 20),
    ID.cigars.bulk=c(0, 0), HS.cigars.bulk=c(0, 1), dp.cigars.bulk=c(40, 25))
compute_cigar_scores(cd)
#>    ID.cigars HS.cigars dp.cigars ID.cigars.bulk HS.cigars.bulk dp.cigars.bulk
#>        <num>     <num>     <num>          <num>          <num>          <num>
#> 1:         1         0        30              0              0             40
#> 2:         0         4        20              0              1             25
#>    id.score.y id.score.x hs.score.y hs.score.x
#>         <num>      <num>      <num>      <num>
#> 1: 0.03333333          0        0.0       0.00
#> 2: 0.00000000          0        0.2       0.04
cd
#>    ID.cigars HS.cigars dp.cigars ID.cigars.bulk HS.cigars.bulk dp.cigars.bulk
#>        <num>     <num>     <num>          <num>          <num>          <num>
#> 1:         1         0        30              0              0             40
#> 2:         0         4        20              0              1             25
#>    id.score.y id.score.x hs.score.y hs.score.x
#>         <num>      <num>      <num>      <num>
#> 1: 0.03333333          0        0.0       0.00
#> 2: 0.00000000          0        0.2       0.04
```
