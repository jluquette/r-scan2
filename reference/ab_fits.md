# Allele balance model parameters

Returns the fitted parameters `a`, `b`, `c` and `d` of the allele
balance Gaussian process, one set per chromosome or averaged over
autosomes. These parameters set how quickly allele balance changes along
the genome.

## Usage

``` r
ab_fits(x, type = c("chromosome", "mean"), keep.cols = FALSE)

# S4 method for class 'SCAN2'
ab_fits(x, type = c("chromosome", "mean"), keep.cols = FALSE)

# S4 method for class 'summary.SCAN2'
ab_fits(x, type = c("chromosome", "mean"), keep.cols = FALSE)

# S4 method for class 'list'
ab_fits(x, type = c("chromosome", "mean"), keep.cols = TRUE)

helper_ab_fits(
  ab.params,
  single.cell,
  type = c("chromosome", "mean"),
  sex.chroms = c(),
  keep.cols = FALSE
)
```

## Arguments

- x:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object, a
  [summary.SCAN2](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)
  object, or a non-empty list whose elements are all `SCAN2` or all
  `summary.SCAN2` objects.

- type:

  `"chromosome"` for one row per chromosome or `"mean"` for one row
  averaged over autosomes.

- keep.cols:

  If `TRUE`, add a `sample` column (and, for `type="chromosome"`, a
  `chromosome` column). If `FALSE`, chromosome names are the row names.
  The list method defaults to `TRUE` so that the rows of different cells
  can be told apart.

- ab.params:

  A data.frame of parameters with one row per chromosome, chromosome
  names as row names and columns `a`, `b`, `c`, `d`.

- single.cell:

  The single cell ID for the `sample` column.

- sex.chroms:

  Chromosome names left out of the mean.

## Value

A data.frame of parameters. For a list of objects, a data.table of the
rows of all objects.

## Details

The model is fitted separately on each chromosome (see
[`K_func()`](https://jluquette.github.io/r-scan2/reference/K_func.md)
for the covariance function the parameters belong to). `type="mean"`
averages every parameter column over chromosomes, leaving out the sex
chromosomes; summary objects also carry the fit's `logp`, which is
averaged too. `type="chromosome"` returns `a`, `b`, `c` and `d` for each
chromosome.

`helper_ab_fits()` does this on a parameter table.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other scan2 object data access:
[`ab_distn()`](https://jluquette.github.io/r-scan2/reference/ab_distn.md),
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
[`name()`](https://jluquette.github.io/r-scan2/reference/name.md),
[`passing()`](https://jluquette.github.io/r-scan2/reference/passing.md),
[`rescue_candidates()`](https://jluquette.github.io/r-scan2/reference/rescue_candidates.md),
[`shared()`](https://jluquette.github.io/r-scan2/reference/shared.md),
[`target_fdr()`](https://jluquette.github.io/r-scan2/reference/target_fdr.md),
[`training()`](https://jluquette.github.io/r-scan2/reference/training.md),
[`version()`](https://jluquette.github.io/r-scan2/reference/version.md)

## Examples

``` r
s <- example_scan2(summary=TRUE)
ab_fits(s)
#>            a        b        c        d
#> 22 -1.783158 1603.077 1.113702 12037.48
ab_fits(s, type="mean")
#>           a        b        c        d     logp
#> 1 -1.783158 1603.077 1.113702 12037.48 -13769.9
ab_fits(list(s, s))
#>    sample chromosome         a        b        c        d
#>    <char>     <char>     <num>    <num>    <num>    <num>
#> 1:    h25         22 -1.783158 1603.077 1.113702 12037.48
#> 2:    h25         22 -1.783158 1603.077 1.113702 12037.48

# The helper on a toy parameter table
p <- data.frame(a=1:2, b=3:4, c=5:6, d=7:8, row.names=c("1", "X"))
helper_ab_fits(p, single.cell="cell1", type="mean", sex.chroms="X")
#>   a b c d
#> 1 1 3 5 7
```
