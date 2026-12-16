# Read a tabix-indexed table into a data.table

Reads a bgzipped, tabix-indexed tab-separated table (such as the GATK,
phasing, CIGAR, binned count and covariate tables made by the SCAN2
pipeline) into a data.table, optionally only one genomic region and only
some columns. SCAN2 reads all of its input tables this way.

## Usage

``` r
read_tabix_header(tf)

tabix_read_only_cols(path, header, colClasses, region = NULL)

read_tabix_data(
  path,
  header,
  region = NULL,
  colClasses = NULL,
  quiet = TRUE,
  ...
)
```

## Arguments

- tf:

  An open
  [Rsamtools::TabixFile](https://rdrr.io/pkg/Rsamtools/man/TabixFile-class.html).

- path:

  Path to a bgzipped table with a tabix index (`.tbi`).

- header:

  The tab-separated column name line. Read from the file if missing.

- colClasses:

  Column types; see Details. `NULL` reads all columns with types guessed
  by
  [`data.table::fread()`](https://rdrr.io/pkg/data.table/man/fread.html).

- region:

  A
  [GenomicRanges::GRanges](https://rdrr.io/pkg/GenomicRanges/man/GRanges-class.html)
  of one or more intervals, read in the order given, or `NULL` to read
  the whole file.

- quiet:

  If `FALSE`, print the number of lines read.

- ...:

  Passed to
  [`data.table::fread()`](https://rdrr.io/pkg/data.table/man/fread.html)
  through
  [`chunked_fread()`](https://jluquette.github.io/r-scan2/reference/chunked_fread.md).

## Value

`read_tabix_data()`: a data.table, with zero rows if nothing is in the
region. `read_tabix_header()`: one string of tab-separated column names.
`tabix_read_only_cols()`: a character vector of data lines.

## Details

The column names come from the last header line (lines starting with
`#`), with the leading `#` removed; `read_tabix_header()` reads them.

`region` must be a single interval. If its chromosome is not in the
file, an empty table with the right columns is returned instead of an
error. Tabix returns every record that overlaps the region, so an indel
starting just before the region would appear in two neighboring regions.
Only records whose `pos` is in the region are kept, so each site belongs
to exactly one region. Tables without a `pos` column (e.g. binned
counts) keep every overlapping record.

`colClasses` can be a character vector with one type per column, in file
order: columns typed `"NULL"`, or beyond the end of the vector, are not
read. To save memory with tables of many cells, they are dropped with
`cut` before parsing. It can also be a list in the
[`data.table::fread()`](https://rdrr.io/pkg/data.table/man/fread.html)
form (e.g. `list(character=c("chr", "refnt"))`), but then all columns
are read.

`read_tabix_data()` reads the file in-process with htslib, and drops
unread columns before parsing. The original reader, which runs `tabix`
and `cut` through [`system()`](https://rdrr.io/r/base/system.html) and
gives the same table, is used instead when
`options(scan2.tabix.reader = "system")` is set.

`tabix_read_only_cols()` returns the raw lines. It runs shell commands:
`tabix` for a region (the tabix program must be installed; Rsamtools is
not enough) or `gunzip` and `grep` for the whole file, piped through
`cut` when columns are dropped. It assumes a one-line header.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other reading input tables:
[`annotate_gatk_counts()`](https://jluquette.github.io/r-scan2/reference/annotate_gatk.md),
[`chunked_fread()`](https://jluquette.github.io/r-scan2/reference/chunked_fread.md),
[`gatk_resample_training_sites()`](https://jluquette.github.io/r-scan2/reference/gatk_resample_training_sites.md),
[`read_gatk_1sample()`](https://jluquette.github.io/r-scan2/reference/read_table_1sample.md)

## Examples

``` r
path <- system.file("extdata", "legacy_tiny_gc_content_bins.tab.gz", package="scan2")
d <- read_tabix_data(path)
head(d)
#>      chr    start      end       GC
#>    <int>    <int>    <int>    <num>
#> 1:    22        0 16199761 0.003882
#> 2:    22 16199761 16300002 0.428537
#> 3:    22 16300002 16343859 0.422966
#> 4:    22 16343859 16345144 0.361089
#> 5:    22 16345144 16347152 0.326693
#> 6:    22 16347152 16349466 0.345722

tf <- Rsamtools::TabixFile(path)
open(tf)
read_tabix_header(tf)
#> [1] "chr\tstart\tend\tGC"
close(tf)

# Reading a region needs the tabix program
if (nzchar(Sys.which("tabix"))) {
    r <- GenomicRanges::GRanges("22:30000001-30010000")
    read_tabix_data(path, region=r, colClasses=c("character", "integer"),
        quiet=FALSE)
}
#> Read 11 lines
#>        chr    start
#>     <char>    <int>
#>  1:     22 29999577
#>  2:     22 30000577
#>  3:     22 30001577
#>  4:     22 30002577
#>  5:     22 30003577
#>  6:     22 30004577
#>  7:     22 30005577
#>  8:     22 30006577
#>  9:     22 30007577
#> 10:     22 30008577
#> 11:     22 30009577
```
