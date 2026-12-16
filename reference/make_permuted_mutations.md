# Make permutations of a cell's mutations in parallel

Generates `n.permutations` random sets of mutations matching the
spectrum of a cell's calls, within its callable regions, split over
`n.chunks` parallel jobs. Used by the SCAN2 pipeline step
`make_permutations.R`.

## Usage

``` r
make_permuted_mutations(
  sc.sample,
  muts,
  callable.bed,
  genome.string,
  genome.file,
  muttype = c("snv", "indel"),
  n.permutations = 10000,
  snv.N = 1e+05,
  indel.K = 1/50,
  n.chunks = 100,
  quiet = TRUE,
  report.mem = TRUE
)
```

## Arguments

- sc.sample:

  Name of the single cell.

- muts:

  A data.frame of the cell's mutations of one type (see
  [`make_perms()`](https://jluquette.github.io/r-scan2/reference/make_perms.md)).

- callable.bed:

  Path to a BED file of the cell's callable regions.

- genome.string:

  Genome string.

- genome.file:

  Path to a bedtools genome file.

- muttype:

  `"snv"` or `"indel"`.

- n.permutations:

  Total number of permutation sets.

- snv.N:

  Random SNV sites per round (`n.sample` of
  [`make_perms()`](https://jluquette.github.io/r-scan2/reference/make_perms.md)).

- indel.K:

  Indel generation scale (`k` of
  [`make_perms()`](https://jluquette.github.io/r-scan2/reference/make_perms.md));
  with 1/50, about 10 of the rarest indel types are made per round.

- n.chunks:

  Number of parallel jobs.

- quiet:

  If `FALSE`, print progress of each chunk.

- report.mem:

  Passed to
  [`perfcheck()`](https://jluquette.github.io/r-scan2/reference/perfcheck.md).

## Value

Invisibly, the combined
[`make_perms()`](https://jluquette.github.io/r-scan2/reference/make_perms.md)
result: a list with `total.solved`, `seed.base`, `seeds.used`, `muts`
and `perms`.

## Details

The permutations are divided about equally among the chunks; each chunk
runs
[`make_perms()`](https://jluquette.github.io/r-scan2/reference/make_perms.md)
with
[`future.apply::future_lapply()`](https://future.apply.futureverse.org/reference/future_lapply.html)
and `future.seed`, which gives every chunk its own random stream, and
the results are joined with
[`concat_perms()`](https://jluquette.github.io/r-scan2/reference/concat_perms.md).
The seed base is made from the SHA-1 hash of `sc.sample`, so different
cells get different random sites. The defaults of `snv.N` and `indel.K`
are tuned for 100 chunks and 10,000 permutations; lower them if the
ratio of permutations to chunks is smaller. A lower `snv.N` spends more
time on `bedtools shuffle` overhead. Permutation generation was removed
with scan2's BSgenome dependency, so this now stops with an error; it is
to be rewritten outside scan2.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other pipeline entry points:
[`combine_permutations()`](https://jluquette.github.io/r-scan2/reference/combine_permutations.md),
[`digest_depth_profile()`](https://jluquette.github.io/r-scan2/reference/digest_depth_profile.md),
[`join_phased_hsnps()`](https://jluquette.github.io/r-scan2/reference/join_phased_hsnps.md),
[`make_callable_regions()`](https://jluquette.github.io/r-scan2/reference/make_callable_regions.md),
[`make_integrated_table()`](https://jluquette.github.io/r-scan2/reference/make_integrated_table.md),
[`mutsig_rescue()`](https://jluquette.github.io/r-scan2/reference/mutsig_rescue.md),
[`perfcheck()`](https://jluquette.github.io/r-scan2/reference/perfcheck.md),
[`run_chunked_pipeline()`](https://jluquette.github.io/r-scan2/reference/run_pipeline.md),
[`single_thread_blas()`](https://jluquette.github.io/r-scan2/reference/single_thread_blas.md)

## Examples

``` r
if (FALSE) { # \dontrun{
# Permutation generation was removed: this now stops with an error
snvs <- passing(example_scan2(), muttype="snv")
permdata <- make_permuted_mutations("h25", muts=snvs,
    callable.bed="callable_regions.bed", genome.string="hs37d5",
    genome.file="hs37d5.genome", muttype="snv", n.permutations=1000)
} # }
```
