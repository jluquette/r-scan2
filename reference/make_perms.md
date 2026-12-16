# Make permutations of a set of mutations

Generates `desired.perms` sets of random mutations in the callable
regions, each with exactly the same spectrum (SBS96 for SNVs, ID83 for
indels) as `muts`. Permutations are the null model for testing whether
mutations are enriched in genomic regions.

## Usage

``` r
make_perms(
  muts,
  genome.file,
  genome.string,
  callable,
  seed.base,
  muttype = c("snv", "indel"),
  n.sample,
  k,
  desired.perms = 1000,
  quiet = FALSE,
  ...
)
```

## Arguments

- muts:

  A data.frame of mutations of one type with columns `chr`, `pos`,
  `refnt`, `altnt`, `muttype` and `mutsig`.

- genome.file:

  Path to a bedtools genome file.

- genome.string:

  Genome string.

- callable:

  Path to a BED file of callable regions.

- seed.base:

  Sample-specific integer from which round seeds are made, so that
  different cells get different random sites.

- muttype:

  `"snv"` or `"indel"`.

- n.sample:

  Random SNV sites per round (see
  [`make_snv_perms_helper()`](https://jluquette.github.io/r-scan2/reference/make_snv_perms_helper.md));
  must be given even for indels.

- k:

  Indel generation scale (see
  [`make_indel_perms_helper()`](https://jluquette.github.io/r-scan2/reference/make_snv_perms_helper.md));
  must be given even for SNVs.

- desired.perms:

  Number of permutation sets wanted.

- quiet:

  If `FALSE`, print progress.

- ...:

  Passed to the helper.

## Value

A list: `total.solved` (number of sets made), `seed.base`, `seeds.used`,
`muts` and `perms`, a list of `desired.perms` data.frames (columns
`chr`, `pos`, `refnt`, `altnt`, `mutsig`). If `muts` has no rows,
`perms` is a list of `NULL`s and `seeds.used` is `NA`. An error if
`muts` has other mutation types or lacks a column.

## Details

Each round calls
[`make_snv_perms_helper()`](https://jluquette.github.io/r-scan2/reference/make_snv_perms_helper.md)
or
[`make_indel_perms_helper()`](https://jluquette.github.io/r-scan2/reference/make_snv_perms_helper.md)
with a new seed, derived from `seed.base` and a random number
(controlled by future's seeding), and adds the sets it solved; rounds
repeat until enough sets exist (it may overshoot). Generating many
random sites per round avoids the constant overhead of
`bedtools shuffle` (5-10 s per call). If a round solves no set, the
number of random sites is increased (up to 10 times); after that it
gives up. For example, n.sample=5e6 gave 218 permutations of a cell with
1023 SNVs in one round (4 minutes). Peak memory is about 4 GB for
n.sample=1e7 or k=1/5.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other permutations:
[`bedtools_permute()`](https://jluquette.github.io/r-scan2/reference/bedtools_permute.md),
[`concat_perms()`](https://jluquette.github.io/r-scan2/reference/concat_perms.md),
[`make_snv_perms_helper()`](https://jluquette.github.io/r-scan2/reference/make_snv_perms_helper.md),
[`select_perms()`](https://jluquette.github.io/r-scan2/reference/select_perms.md)

## Examples

``` r
if (FALSE) { # \dontrun{
# Permutation generation was removed: this now stops with an error
snvs <- passing(example_scan2(), muttype="snv")
p <- make_perms(muts=snvs, genome.file="hs37d5.genome", genome.string="hs37d5",
    callable="callable_regions.bed", seed.base=1, muttype="snv",
    n.sample=1e6, k=1/50, desired.perms=100)
} # }
```
