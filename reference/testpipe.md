# Run the SCAN2 pipeline on a shipped test data set

Runs the full SCAN2 analysis of single cell `h25` on one of the test
data sets shipped with scan2 (or on a custom set) and returns the
[SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
object. Use it to check an installation, or with
[`test_output()`](https://jluquette.github.io/r-scan2/reference/test_output.md)
to compare the results with the original SCAN-SNV calls.

## Usage

``` r
testpipe(
  test.data = c("legacy_tiny", "legacy_chr22", "hg38_tiny", "legacy_custom"),
  custom = NULL,
  legacy = TRUE,
  n.cores = parallelly::availableCores(),
  rebuild.integrated.table = TRUE,
  report.mem = FALSE
)
```

## Arguments

- test.data:

  Which test set to run, see Details.

- custom:

  For `test.data="legacy_custom"`: a list with `sc.sample`, the single
  cell to analyze, and `path`, the directory holding the input files
  (named like the shipped ones without the test set prefix, e.g.
  `mmq60.tab.gz`, `config.yaml`).

- legacy:

  If `TRUE`, use the test config as shipped, which sets
  `mimic_legacy: true` to reproduce the original SCAN-SNV pipeline. If
  `FALSE`, run the current (production) code path from a copy of the
  config with `mimic_legacy: false`, and use the prebuilt production
  integrated table.

- n.cores:

  Number of cores. If more than 1, sets
  `future::plan(future::multicore)` with that many workers; the plan is
  left in place afterwards.

- rebuild.integrated.table:

  If `TRUE`, build the integrated table from the raw GATK tables into a
  temporary file, which tests the table building code. If `FALSE`, use
  the prebuilt table shipped with the test set; this is faster, and only
  needs rebuilding when the parsing code changes.

- report.mem:

  Passed to
  [`perfcheck()`](https://jluquette.github.io/r-scan2/reference/perfcheck.md):
  report memory use of each step. Each report runs
  [`gc()`](https://rdrr.io/r/base/gc.html) twice, which more than
  doubles the runtime on test data.

## Value

A [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
object with the attributes `testpipe.oldfiles`, `testpipe.legacy`,
`testpipe.test.data` and `testpipe.custom`, which
[`test_output()`](https://jluquette.github.io/r-scan2/reference/test_output.md)
reads. An error if `test.data="legacy_custom"` and `custom` is `NULL`.

## Details

The steps are those of the pipeline: optionally rebuild the integrated
table with
[`make_integrated_table()`](https://jluquette.github.io/r-scan2/reference/make_integrated_table.md),
then
[`make_scan()`](https://jluquette.github.io/r-scan2/reference/make_scan.md)
and
[`run_pipeline()`](https://jluquette.github.io/r-scan2/reference/run_pipeline.md)
with the AB fits, CIGAR, depth, binned count and sensitivity covariate
files of the test set. The genome is always split into the chunks one
worker would use, whatever `n.cores` is, because AB estimates near chunk
edges depend slightly on where chunks start; this keeps results
identical at any number of cores.

The test sets are:

- `legacy_tiny`: 2 Mb of chromosome 22 (hs37d5) from the legacy test
  set.

- `legacy_chr22`: all of chromosome 22 (hs37d5).

- `hg38_tiny`: chr22:30-32 Mb on hg38. It has no original SCAN-SNV
  calls, so
  [`test_output()`](https://jluquette.github.io/r-scan2/reference/test_output.md)
  cannot check it; it is tested against recorded baselines only.

- `legacy_custom`: files given in `custom`.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

[`example_scan2()`](https://jluquette.github.io/r-scan2/reference/example_scan2.md),
which caches the `legacy_tiny` result for examples.

Other testing:
[`example_scan2()`](https://jluquette.github.io/r-scan2/reference/example_scan2.md),
[`test_output()`](https://jluquette.github.io/r-scan2/reference/test_output.md)

## Examples

``` r
if (FALSE) { # \dontrun{
# Takes about 40 s on one core (more with rebuild.integrated.table=TRUE)
x <- testpipe("legacy_tiny", n.cores=1)
test_output(x)
} # }
```
