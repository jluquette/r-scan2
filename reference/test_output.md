# Compare test pipeline results with the original SCAN-SNV calls

Checks the output of
[`testpipe()`](https://jluquette.github.io/r-scan2/reference/testpipe.md)
against the somatic genotype tables of the original (legacy) SCAN-SNV
pipeline shipped with the test data, column by column, and prints a
report. Use it to confirm that a code change or a new installation
reproduces the legacy results.

## Usage

``` r
test_output(
  pipeline.output,
  test.data = attr(pipeline.output, "testpipe.test.data"),
  custom = attr(pipeline.output, "testpipe.custom"),
  legacy = attr(pipeline.output, "testpipe.legacy"),
  old.files = attr(pipeline.output, "testpipe.oldfiles"),
  verbose = TRUE
)
```

## Arguments

- pipeline.output:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object from
  [`testpipe()`](https://jluquette.github.io/r-scan2/reference/testpipe.md).

- test.data, custom, legacy:

  The test set, custom file list and mode used; read from the attributes
  [`testpipe()`](https://jluquette.github.io/r-scan2/reference/testpipe.md)
  sets.

- old.files:

  If `TRUE`, also compare CIGAR counts and scores (valid only when the
  old CIGAR files were used, as
  [`testpipe()`](https://jluquette.github.io/r-scan2/reference/testpipe.md)
  does).

- verbose:

  If `TRUE`, print a line for every passing check; otherwise a dot.
  Failures are always printed.

## Value

Invisibly, a data.frame with one row per check and columns `muttype`,
`test` (the column checked), `nfail` (the number of differing sites;
`NA` if the two inputs have different lengths) and `detail`. An error
for `test.data="hg38_tiny"`, which has no legacy calls.

## Details

For SNVs and indels separately, both tables are restricted to comparable
sites. The legacy table keeps sites with bulk depth of at least 11,
single cell depth of at least 6 and no low-MAPQ alt reads in bulk. The
new table keeps sites that pass the SNV static filter cutoffs (bulk
depth, single cell depth and alt reads, dbSNP), with no alt reads in
bulk, bulk genotype `0/0`, no low-MAPQ alt reads in bulk and, for
indels, presence in the cross-sample panel. In legacy mode, sites not
admitted to FDR prior estimation are also not scored, so they cannot be
compared. If the site sets differ, an error line is printed and the
comparison uses their intersection.

Exact equality is checked for positions, genotypes, depths and test
flags; a tolerance of `1e-6` is used for allele balance, p-values, FDRs
and CIGAR scores. `ab` is compared as `min(ab, 1-ab)` and `gp.mu` by
absolute value. For indels the cross-sample panel columns are also
compared. CIGAR counts and scores are compared only when `old.files` is
`TRUE`, because the current CIGAR counting (pysam) does not reproduce
the legacy counts (samtools) exactly.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other testing:
[`example_scan2()`](https://jluquette.github.io/r-scan2/reference/example_scan2.md),
[`testpipe()`](https://jluquette.github.io/r-scan2/reference/testpipe.md)

## Examples

``` r
if (FALSE) { # \dontrun{
# Runs the test pipeline first: about 40 s
x <- testpipe("legacy_tiny", n.cores=1)
res <- test_output(x, verbose=FALSE)
res[!is.na(res$nfail) & res$nfail > 0, ]
} # }
```
