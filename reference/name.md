# Sample names, amplification, bulk and sex of SCAN2 objects

Read the basic sample metadata stored in a SCAN2 object: the single cell
ID, the whole-genome amplification protocol, the matched bulk ID and the
sex. Use them to label results or to split a list of cells into groups.

## Usage

``` r
name(x)

# S4 method for class 'SCAN2'
name(x)

# S4 method for class 'summary.SCAN2'
name(x)

# S4 method for class 'list'
name(x)

amp(x)

# S4 method for class 'SCAN2'
amp(x)

# S4 method for class 'summary.SCAN2'
amp(x)

# S4 method for class 'list'
amp(x)

bulk(x)

# S4 method for class 'SCAN2'
bulk(x)

# S4 method for class 'summary.SCAN2'
bulk(x)

# S4 method for class 'list'
bulk(x)

sex(x)

# S4 method for class 'SCAN2'
sex(x)

# S4 method for class 'summary.SCAN2'
sex(x)

# S4 method for class 'list'
sex(x)
```

## Arguments

- x:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object, a
  [summary.SCAN2](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)
  object, or a non-empty list whose elements are all `SCAN2` or all
  `summary.SCAN2` objects.

## Value

- `name()`: the single cell ID, a character string. For a list, a
  character vector with one ID per element.

- `amp()`: the amplification protocol (for example `"MDA"` or `"PTA"`),
  named by the single cell ID.

- `bulk()`: the bulk sample ID, named by the single cell ID.

- `sex()`: the sample's sex (`"male"` or `"female"`), which decides
  whether X and Y are treated as haploid (see
  [`haploid_chroms()`](https://jluquette.github.io/r-scan2/reference/haploid_chroms.md)),
  named by the single cell ID.

For a list, `amp()`, `bulk()` and `sex()` return a named character
vector with one element per object.

## Details

Each function has a method for
[SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
objects, for
[summary.SCAN2](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)
objects and for a list of either. The list methods apply the function to
every element and simplify the result with
[`base::sapply()`](https://rdrr.io/r/base/lapply.html). A list that is
empty or mixes `SCAN2` and `summary.SCAN2` objects is an error.

The values are set from the configuration when the object is made by
[`make_scan()`](https://jluquette.github.io/r-scan2/reference/make_scan.md).

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other scan2 object data access:
[`ab_distn()`](https://jluquette.github.io/r-scan2/reference/ab_distn.md),
[`ab_fits()`](https://jluquette.github.io/r-scan2/reference/ab_fits.md),
[`abmodel_cov()`](https://jluquette.github.io/r-scan2/reference/abmodel_cov.md),
[`analyzable_basepairs()`](https://jluquette.github.io/r-scan2/reference/analyzable_basepairs.md),
[`binned_counts()`](https://jluquette.github.io/r-scan2/reference/binned_counts.md),
[`callstats()`](https://jluquette.github.io/r-scan2/reference/callstats.md),
[`config()`](https://jluquette.github.io/r-scan2/reference/config.md),
[`dat()`](https://jluquette.github.io/r-scan2/reference/dat.md),
[`dp_distn()`](https://jluquette.github.io/r-scan2/reference/dp_distn.md),
[`dptab()`](https://jluquette.github.io/r-scan2/reference/dptab.md),
[`gc_bias()`](https://jluquette.github.io/r-scan2/reference/gc_bias.md),
[`mapd()`](https://jluquette.github.io/r-scan2/reference/mapd.md),
[`mean_coverage()`](https://jluquette.github.io/r-scan2/reference/mean_coverage.md),
[`mnv()`](https://jluquette.github.io/r-scan2/reference/mnv.md),
[`mutburden()`](https://jluquette.github.io/r-scan2/reference/mutburden.md),
[`mutsig()`](https://jluquette.github.io/r-scan2/reference/mutsig.md),
[`passing()`](https://jluquette.github.io/r-scan2/reference/passing.md),
[`rescue_candidates()`](https://jluquette.github.io/r-scan2/reference/rescue_candidates.md),
[`shared()`](https://jluquette.github.io/r-scan2/reference/shared.md),
[`target_fdr()`](https://jluquette.github.io/r-scan2/reference/target_fdr.md),
[`training()`](https://jluquette.github.io/r-scan2/reference/training.md),
[`version()`](https://jluquette.github.io/r-scan2/reference/version.md)

## Examples

``` r
s <- example_scan2(summary=TRUE)
name(s)
#> [1] "h25"
amp(s)
#>   h25 
#> "MDA" 
bulk(s)
#>      h25 
#> "hunamp" 
sex(s)
#>      h25 
#> "female" 

# A list of objects gives one value per object
sex(list(s, s))
#>      h25      h25 
#> "female" "female" 
```
