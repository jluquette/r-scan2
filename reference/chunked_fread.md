# Parse text lines into a data.table in chunks

Parses tab-separated lines with
[`data.table::fread()`](https://rdrr.io/pkg/data.table/man/fread.html),
one chunk of `nlines.per.chunk` lines at a time, and binds the chunks
together.
[`read_tabix_data()`](https://jluquette.github.io/r-scan2/reference/read_tabix_data.md)
uses it because a single `fread()` of a very large character vector can
stop early with a warning and silently lose rows.

## Usage

``` r
chunked_fread(header, data, nlines.per.chunk = 1e+06, ...)
```

## Arguments

- header:

  The tab-separated column name line.

- data:

  A character vector of tab-separated data lines, without the header.

- nlines.per.chunk:

  Number of lines parsed per `fread()` call.

- ...:

  Passed to
  [`data.table::fread()`](https://rdrr.io/pkg/data.table/man/fread.html),
  e.g. `colClasses`.

## Value

A data.table with the header's columns and one row per line.

## Details

Any warning from `fread()` is turned into an error, so that a partly
read table is never returned. Chunking does not remove the limit
entirely: a chunk with very many columns can still be too large. The
SCAN2 pipeline avoids this by reading the genome in small regions or
only a few samples' columns.

Empty `data` gives a zero-row table with the header's columns.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other reading input tables:
[`annotate_gatk_counts()`](https://jluquette.github.io/r-scan2/reference/annotate_gatk.md),
[`gatk_resample_training_sites()`](https://jluquette.github.io/r-scan2/reference/gatk_resample_training_sites.md),
[`read_gatk_1sample()`](https://jluquette.github.io/r-scan2/reference/read_table_1sample.md),
[`read_tabix_header()`](https://jluquette.github.io/r-scan2/reference/read_tabix_data.md)

## Examples

``` r
lines <- c("22\t100\tA", "22\t200\tC", "22\t300\tG")
chunked_fread(header="chr\tpos\trefnt", data=lines, nlines.per.chunk=2)
#>      chr   pos  refnt
#>    <int> <int> <char>
#> 1:    22   100      A
#> 2:    22   200      C
#> 3:    22   300      G
chunked_fread(header="chr\tpos", data=character(0))
#> Empty data.table (0 rows and 2 cols): chr,pos
```
