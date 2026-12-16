# Null sites for the CIGAR filters

Returns the germline het sites against which
[`cigar_emp_score()`](https://jluquette.github.io/r-scan2/reference/cigar_emp_score.md)
compares candidate sites: either taken from the object, or read from a
table of null sites with precomputed scores. Used by
[`compute_excess_cigar_scores()`](https://jluquette.github.io/r-scan2/reference/compute_excess_cigar_scores.md).

## Usage

``` r
cigar_get_null_sites(object, path = NULL, legacy = TRUE)
```

## Arguments

- object:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object on which
  [`add_cigar_data()`](https://jluquette.github.io/r-scan2/reference/add_cigar_data.md)
  has been run. Not used if `path` is given.

- path:

  Path to a table of null sites, read with
  [`data.table::fread()`](https://rdrr.io/pkg/data.table/man/fread.html);
  `NULL` to take them from `object`.

- legacy:

  If `TRUE`, use only resampled training sites; otherwise all training
  sites.

## Value

A
[data.table::data.table](https://rdrr.io/pkg/data.table/man/data.table.html)
of null sites. From `object`, the matching rows of its `gatk` table with
rates added by
[`compute_cigar_scores()`](https://jluquette.github.io/r-scan2/reference/compute_cigar_scores.md);
from `path`, the file's contents.

## Details

Scoring is quadratic in the number of null sites, so by default
(`legacy=TRUE`) only the resampled training sites are used, as in the
original SCAN2; `legacy=FALSE` uses all training sites, which can be
very slow.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other cigar filters:
[`cigar_emp_score()`](https://jluquette.github.io/r-scan2/reference/cigar_emp_score.md),
[`compute_cigar_scores()`](https://jluquette.github.io/r-scan2/reference/compute_cigar_scores.md),
[`read_cigar_data()`](https://jluquette.github.io/r-scan2/reference/read_cigar_data.md)

## Examples

``` r
x <- example_scan2()
nrow(cigar_get_null_sites(x))
#> [1] 104
nrow(cigar_get_null_sites(x, legacy=FALSE))
#> [1] 929
path <- system.file("extdata", "legacy_tiny_cigardata.tab.gz", package="scan2")
head(cigar_get_null_sites(path=path))
#>     #chr      pos  refnt  altnt muttype M.cigars ID.cigars HS.cigars
#>    <int>    <int> <char> <char>  <char>    <int>     <int>     <int>
#> 1:    22 30047891      C      G     snv       34         1         0
#> 2:    22 30121648      G      A     snv       61         0         3
#> 3:    22 30186759      C      G     snv       67         0         4
#> 4:    22 30205636      C      T     snv      104         1         8
#> 5:    22 30302275      G      A     snv       17         8         1
#> 6:    22 30329808      C      T     snv       15         1         1
#>    other.cigars dp.cigars M.cigars.bulk ID.cigars.bulk HS.cigars.bulk
#>           <int>     <int>         <int>          <int>          <int>
#> 1:            0        33            53              0              0
#> 2:            0        61            31              0              0
#> 3:            0        67            48              0              0
#> 4:            0       103            40              0              0
#> 5:            0         9            69             30              1
#> 6:            0        14            43              0              0
#>    other.cigars.bulk dp.cigars.bulk  id.score.y id.score.x hs.score.y
#>                <int>          <int>       <num>      <num>      <num>
#> 1:                 0             53 0.030303030  0.0000000 0.00000000
#> 2:                 0             31 0.000000000  0.0000000 0.04918033
#> 3:                 0             48 0.000000000  0.0000000 0.05970149
#> 4:                 0             40 0.009708738  0.0000000 0.07766990
#> 5:                 0             39 0.888888889  0.7692308 0.11111111
#> 6:                 0             43 0.071428571  0.0000000 0.07142857
#>    hs.score.x   id.score   hs.score
#>         <num>      <num>      <num>
#> 1: 0.00000000 0.31707317 1.00000000
#> 2: 0.00000000 1.00000000 0.51219512
#> 3: 0.00000000 1.00000000 0.46341463
#> 4: 0.00000000 0.41463415 0.36585366
#> 5: 0.02564103 0.02439024 0.02439024
#> 6: 0.00000000 0.19512195 0.41463415
```
