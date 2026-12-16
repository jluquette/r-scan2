# Mutation signature-based rescue for a batch of cells

Rescues likely true mutations that failed calling only as possible
pre-amplification artifacts, using the difference between the true
mutation signature and the artifact signature, for many cells at once.
The cells share one true signature built from all their high quality
calls. This is the SCAN2 pipeline's rescue step (`mutsig_rescue.R`).

## Usage

``` r
mutsig_rescue(
  object.paths,
  add.muts = NULL,
  rescue.target.fdr = 0.01,
  artifact.sigs = list(snv = utils::data(snv.artifact.signature.v3), indel =
    utils::data(indel.artifact.signature.v1)),
  true.sig = NULL,
  report.mem = TRUE
)
```

## Arguments

- object.paths:

  Character vector of paths to SCAN2 object `.rda` files. Its names must
  be the output paths, which must not exist yet.

- add.muts:

  Optional
  [data.table::data.table](https://rdrr.io/pkg/data.table/man/data.table.html)
  of additional somatic mutations, with columns `muttype` and `mutsig`,
  for building the true signature: e.g. from other single cell projects
  or other technologies (NanoSeq, META-CS), if they share the same
  mutational processes. From other SCAN2 runs, use only VAF-based
  (`pass`) calls, not rescued ones. Use with care: technical biases or
  artifacts of other experiments can skew the signature.

- rescue.target.fdr:

  FDR cutoff for rescued mutations, applied to the signature-adjusted
  FDR.

- artifact.sigs:

  List with elements `snv` and `indel`: the *names* of variables holding
  the artifact signatures, found with
  [`base::get()`](https://rdrr.io/r/base/get.html). The defaults are
  signatures derived from 52 human neurons in Luquette et al. 2022,
  shipped as data sets.

- true.sig:

  Optional list with elements `snv` and `indel` of true signatures (as
  from `as_spectrum(sbs96(...))`); normally computed from the calls.

- report.mem:

  Passed to
  [`perfcheck()`](https://jluquette.github.io/r-scan2/reference/perfcheck.md).

## Value

A list: `muts`, a
[data.table::data.table](https://rdrr.io/pkg/data.table/man/data.table.html)
of all VAF-based and rescued calls of the cells (with `sample` and
`bulk.sample` columns and the cell's genotype column renamed `scgt`),
and `sig.homogeneity.tests`, a table of the signature homogeneity test
of each cell and mutation type with Bonferroni, Holm and
Benjamini-Hochberg adjusted values. The rescued objects are written to
the output files as a variable named `results`. An error if
`object.paths` has no names, an output file exists or `add.muts` lacks
columns.

## Details

The steps are:

1.  Load each object and keep its rescue candidates
    ([`reduce_table()`](https://jluquette.github.io/r-scan2/reference/reduce_table.md)).

2.  Build the true SBS96 and ID83 spectra from the cells' high quality
    calls
    ([`get_high_quality_mutations()`](https://jluquette.github.io/r-scan2/reference/get_high_quality_mutations.md))
    plus `add.muts`, unless `true.sig` is given. Mutation types with no
    calls are skipped.

3.  Load each object again, run
    [`mutsig_rescue_one()`](https://jluquette.github.io/r-scan2/reference/mutsig_rescue_one.md)
    for each mutation type, and save it to its output file.

Finally the signature homogeneity test p-values of all cells are
corrected for multiple testing, separately for SNVs and indels. Cells
are processed in parallel with
[`future.apply::future_lapply()`](https://future.apply.futureverse.org/reference/future_lapply.html);
this needs about 6 GB of RAM per core.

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
[`make_permuted_mutations()`](https://jluquette.github.io/r-scan2/reference/make_permuted_mutations.md),
[`perfcheck()`](https://jluquette.github.io/r-scan2/reference/perfcheck.md),
[`run_chunked_pipeline()`](https://jluquette.github.io/r-scan2/reference/run_pipeline.md),
[`single_thread_blas()`](https://jluquette.github.io/r-scan2/reference/single_thread_blas.md)

## Examples

``` r
if (FALSE) { # \dontrun{
# Needs saved SCAN2 objects of real cells; about 6 GB of RAM per core
in.rdas <- c("cell1/scan2_object.rda", "cell2/scan2_object.rda")
out.rdas <- c("cell1/rescued_object.rda", "cell2/rescued_object.rda")
res <- mutsig_rescue(setNames(in.rdas, out.rdas), rescue.target.fdr=0.01)
res$sig.homogeneity.tests
} # }
```
