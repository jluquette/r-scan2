# Write the integrated table

Writes the integrated table made by
[`make_integrated_table()`](https://jluquette.github.io/r-scan2/reference/make_integrated_table.md)
as a tab-separated file, compresses it with bgzip and indexes it with
tabix, so that it can be read by region.

## Usage

``` r
write_integrated_table(
  inttab,
  out.tab,
  out.tab.gz = paste0(out.tab, ".gz"),
  overwrite = FALSE
)
```

## Arguments

- inttab:

  The integrated table, a
  [data.table::data.table](https://rdrr.io/pkg/data.table/man/data.table.html)
  whose first two columns are chromosome and position.

- out.tab:

  Path for the uncompressed table.

- out.tab.gz:

  Path for the compressed table; by default `out.tab` with `.gz` added.

- overwrite:

  If `FALSE`, stop if either output file exists.

## Value

The path of the tabix index (`out.tab.gz` with `.tbi` added), as
returned by
[`Rsamtools::indexTabix()`](https://rdrr.io/pkg/Rsamtools/man/indexTabix.html).

## Details

The header line starts with `#` so that tabix skips it. The uncompressed
file `out.tab` is left in place.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other file writing:
[`helper_vcf_header()`](https://jluquette.github.io/r-scan2/reference/write_vcf.md)

## Examples

``` r
if (nzchar(Sys.which("tabix"))) {
    path <- system.file("extdata", "legacy_tiny_integrated_table.tab.gz", package="scan2")
    inttab <- read_tabix_data(path)
    out <- tempfile(fileext=".tab")
    write_integrated_table(inttab, out.tab=out, out.tab.gz=paste0(out, ".gz"))
}
#> [1] "/tmp/RtmpdFrxiy/file1e053843d6b1.tab.gz.tbi"
```
