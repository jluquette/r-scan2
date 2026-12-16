# Concatenate permutations made in chunks

Combines the results of several
[`make_perms()`](https://jluquette.github.io/r-scan2/reference/make_perms.md)
calls for the same cell, such as the parallel chunks of
[`make_permuted_mutations()`](https://jluquette.github.io/r-scan2/reference/make_permuted_mutations.md),
into one. To combine permutations of different cells, use
[`combine_permutations()`](https://jluquette.github.io/r-scan2/reference/combine_permutations.md).

## Usage

``` r
concat_perms(permlist)
```

## Arguments

- permlist:

  A list of
  [`make_perms()`](https://jluquette.github.io/r-scan2/reference/make_perms.md)
  results. All must have the same `seed.base` and the same number of
  input mutations.

## Value

A list like that of
[`make_perms()`](https://jluquette.github.io/r-scan2/reference/make_perms.md):
summed `total.solved`, all `seeds.used` and all `perms` concatenated,
and `seed.base` and `muts` from the first element. An error if
`seed.base` or the number of mutations differ.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other permutations:
[`bedtools_permute()`](https://jluquette.github.io/r-scan2/reference/bedtools_permute.md),
[`make_perms()`](https://jluquette.github.io/r-scan2/reference/make_perms.md),
[`make_snv_perms_helper()`](https://jluquette.github.io/r-scan2/reference/make_snv_perms_helper.md),
[`select_perms()`](https://jluquette.github.io/r-scan2/reference/select_perms.md)

## Examples

``` r
p1 <- list(total.solved=2, seed.base=7, seeds.used=11, muts=data.frame(chr="22"),
    perms=list(data.frame(chr="22", pos=1L), data.frame(chr="22", pos=2L)))
p2 <- list(total.solved=1, seed.base=7, seeds.used=12, muts=data.frame(chr="22"),
    perms=list(data.frame(chr="22", pos=3L)))
p <- concat_perms(list(p1, p2))
p$total.solved
#> [1] 3
length(p$perms)
#> [1] 3
```
