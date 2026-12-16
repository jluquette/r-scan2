# Select random sites that match a mutation spectrum

From a pool of random sites with assigned mutation channels, takes as
many complete permutation sets as possible, each with exactly the same
number of sites per channel as `spectrum.to.match`.

## Usage

``` r
select_perms(spectrum.to.match, perms, quiet = FALSE)
```

## Arguments

- spectrum.to.match:

  Table of mutation counts per channel (e.g.
  `table(sbs96(muts$mutsig))`).

- perms:

  A data.frame of random sites with a column `mutsig`, an ordered factor
  with the same levels as `spectrum.to.match`, and `pos`.

- quiet:

  If `FALSE`, print the counts and limiting channels.

## Value

A list: `k`, the number of complete sets, and `perms`, a data.frame of
`k` sets' worth of sites, grouped by channel (not yet split into sets).
If not even one set can be made, `k=0` and `perms=NULL`.

## Details

The number of sets `k` is the smallest, over channels with mutations, of
the number of random sites in the channel divided by the number of
mutations in it. The pool is shuffled and, for each channel, the first
`k` times its count are taken, which is a random subset.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other permutations:
[`bedtools_permute()`](https://jluquette.github.io/r-scan2/reference/bedtools_permute.md),
[`concat_perms()`](https://jluquette.github.io/r-scan2/reference/concat_perms.md),
[`make_perms()`](https://jluquette.github.io/r-scan2/reference/make_perms.md),
[`make_snv_perms_helper()`](https://jluquette.github.io/r-scan2/reference/make_snv_perms_helper.md)

## Examples

``` r
spectrum <- table(sbs96(c("ACA:C>A", "ACA:C>A", "TCG:C>T")))
pool <- data.frame(chr="22", pos=1:30,
    mutsig=sbs96(rep(c("ACA:C>A", "TCG:C>T", "GCG:C>T"), each=10)))
set.seed(3)
sel <- select_perms(spectrum, pool, quiet=TRUE)
sel$k
#> [1] 5
table(droplevels(sel$perms$mutsig))
#> 
#> ACA:C>A TCG:C>T 
#>      10       5 
```
