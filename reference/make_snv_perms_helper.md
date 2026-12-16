# Generate random SNV or indel sites with a given spectrum (removed)

One round of permutation generation: draw many random sites in the
callable regions, turn them into random mutations, classify them and
keep as many sets matching the spectrum as possible.
[`make_perms()`](https://jluquette.github.io/r-scan2/reference/make_perms.md)
calls these repeatedly until it has enough sets.

## Usage

``` r
make_snv_perms_helper(
  muts,
  spectrum,
  genome.file,
  callable,
  seed,
  n.sample = 50000,
  quiet = FALSE
)

make_indel_perms_helper(
  spectrum,
  genome.file,
  callable,
  seed,
  k = 1/50,
  quiet = FALSE
)
```

## Arguments

- muts:

  A data.frame of the real mutations, with columns `refnt` and `altnt`
  (SNVs only).

- spectrum:

  Table of mutation counts per channel to match.

- genome.file:

  Path to a bedtools genome file.

- callable:

  Path to a BED file of callable regions.

- seed:

  Random seed for `bedtools shuffle`.

- n.sample:

  Number of random SNV sites to draw.

- quiet:

  If `FALSE`, print progress and memory use.

- k:

  Scale of the number of random indels drawn.

## Value

Does not return: always an error.

## Details

Both now stop with an error. Making random mutations needs the reference
sequence, and scan2 no longer depends on the BSgenome genome packages.
Permutation generation is to be rewritten outside scan2.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other permutations:
[`bedtools_permute()`](https://jluquette.github.io/r-scan2/reference/bedtools_permute.md),
[`concat_perms()`](https://jluquette.github.io/r-scan2/reference/concat_perms.md),
[`make_perms()`](https://jluquette.github.io/r-scan2/reference/make_perms.md),
[`select_perms()`](https://jluquette.github.io/r-scan2/reference/select_perms.md)
