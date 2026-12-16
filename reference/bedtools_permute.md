# Random genome positions within callable regions

Draws `n.sample` random, distinct single-base positions inside the
callable regions with `bedtools shuffle`. These are the raw material for
mutation permutations.

## Usage

``` r
bedtools_permute(n.sample, genome.file, callable, seed)
```

## Arguments

- n.sample:

  Number of positions to draw.

- genome.file:

  Path to a bedtools genome file: one chromosome and its length per
  line, tab-separated.

- callable:

  Path to a BED file of regions where positions may be placed.

- seed:

  Random seed for `bedtools shuffle`.

## Value

A data.frame with columns `chr` (character) and `pos`, with `n.sample`
rows. An error if too few positions were generated, if `n.sample` is too
large, or if positions are duplicated.

## Details

A dummy BED file of `n.sample` positions (plus 5%) is shuffled into the
`callable` regions with
[`bedtoolsr::bt.shuffle()`](https://rdrr.io/pkg/bedtoolsr/man/bt.shuffle.html)
(`noOverlapping=TRUE`). Positions below 50 are dropped, since BED is
0-based and position 0 would fail sequence lookup; then the first
`n.sample` are kept. Because the dummy file is built on the first
chromosome of `genome.file`, `n.sample` cannot exceed that chromosome's
length. Needs bedtools on the `PATH`.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other permutations:
[`concat_perms()`](https://jluquette.github.io/r-scan2/reference/concat_perms.md),
[`make_perms()`](https://jluquette.github.io/r-scan2/reference/make_perms.md),
[`make_snv_perms_helper()`](https://jluquette.github.io/r-scan2/reference/make_snv_perms_helper.md),
[`select_perms()`](https://jluquette.github.io/r-scan2/reference/select_perms.md)

## Examples

``` r
if (FALSE) { # \dontrun{
# Needs bedtools and a bedtools genome file
bedtools_permute(n.sample=1000, genome.file="hs37d5.genome",
    callable="callable_regions.bed", seed=1)
} # }
```
