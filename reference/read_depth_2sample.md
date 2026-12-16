# Read depths of one single cell and its bulk from a joint depth matrix

The SCAN2 pipeline records the sequencing depth of every sample at every
base in one tabix-indexed table, the joint depth matrix. These functions
read the two columns for one single cell and its matched bulk.
`read_depth_2sample()` returns the depths themselves;
`digest_depth_2sample()` counts bases by (single cell depth, bulk
depth), which is how the pipeline profiles depth for sensitivity and
burden estimates (see
[`digest_depth_profile()`](https://jluquette.github.io/r-scan2/reference/digest_depth_profile.md));
`compute_callable_region()` returns the regions where both depths pass
minimums, used by
[`make_callable_regions()`](https://jluquette.github.io/r-scan2/reference/make_callable_regions.md).

## Usage

``` r
read_depth_2sample(
  path,
  sc.sample,
  bulk.sample,
  keep.coords = TRUE,
  region = NULL,
  quiet = FALSE
)

digest_depth_2sample(
  path,
  sc.sample,
  bulk.sample,
  clamp.dp = 500,
  region = NULL,
  quiet = FALSE
)

compute_callable_region(
  path,
  sc.sample,
  bulk.sample,
  min.sc.dp,
  min.bulk.dp,
  region = NULL,
  quiet = FALSE
)
```

## Arguments

- path:

  Path to the bgzipped, tabix-indexed joint depth matrix.

- sc.sample, bulk.sample:

  Column names of the single cell and the bulk.

- keep.coords:

  If `TRUE`, also return the chromosome and position columns. Dropping
  them halves the memory used.

- region:

  A
  [GenomicRanges::GRanges](https://rdrr.io/pkg/GenomicRanges/man/GRanges-class.html)
  with a single interval to read, or `NULL` to read the whole file.

- quiet:

  If `FALSE`, print which columns are read.

- clamp.dp:

  Maximum depth recorded; higher depths are counted as `clamp.dp`.

- min.sc.dp, min.bulk.dp:

  Minimum single cell and bulk depth for a base to be callable.

## Value

`read_depth_2sample()`: a
[data.table::data.table](https://rdrr.io/pkg/data.table/man/data.table.html)
with columns `chr` and `pos` (if `keep.coords`), then the single cell
and bulk depths (integer), named after the samples.

`digest_depth_2sample()`: a `table` of `clamp.dp + 1` by `clamp.dp + 1`
base counts; rows are single cell depths and columns bulk depths, from 0
to `clamp.dp`. All zeros if no bases are read.

`compute_callable_region()`: a
[GenomicRanges::GRanges](https://rdrr.io/pkg/GenomicRanges/man/GRanges-class.html)
of the bases with single cell depth at least `min.sc.dp` and bulk depth
at least `min.bulk.dp`, with adjacent bases merged.

Each stops with an error if a sample is not a column of the matrix.

## Details

The matrix must be bgzipped and tabix-indexed with a header line whose
first two columns are the chromosome and position, followed by one depth
column per sample, named by sample. Only the needed columns are read,
which matters for projects with tens to hundreds of cells. Reading a
`region` needs the `tabix` command line tool; without a region the whole
file is read with `gunzip`.

`digest_depth_2sample()` caps both depths at `clamp.dp`, so the last row
and column count all bases at that depth or more. The table always has
`clamp.dp + 1` rows and columns, even if few depths occur.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## Examples

``` r
if (nzchar(Sys.which("tabix"))) {
    # A tiny joint depth matrix for 10 bases of chromosome 22
    tab <- tempfile(fileext=".tab")
    writeLines(c("#chr\tpos\th25\thunamp",
        paste("22", 1001:1010, c(0, 3, 8, 12, 15, 9, 4, 0, 20, 30),
            c(25, 28, 30, 31, 29, 30, 27, 26, 33, 35), sep="\t")), tab)
    gz <- Rsamtools::bgzip(tab)
    Rsamtools::indexTabix(gz, seq=1, start=2, end=2, comment="#")

    print(read_depth_2sample(gz, sc.sample="h25", bulk.sample="hunamp"))
    region <- GenomicRanges::GRanges("22", IRanges::IRanges(1003, 1006))
    print(read_depth_2sample(gz, "h25", "hunamp", region=region, keep.coords=FALSE,
        quiet=TRUE))

    dptab <- digest_depth_2sample(gz, "h25", "hunamp", clamp.dp=40, quiet=TRUE)
    print(dim(dptab))
    print(dptab["12", "31"])   # bases with single cell depth 12 and bulk depth 31

    compute_callable_region(gz, "h25", "hunamp", min.sc.dp=6, min.bulk.dp=11, quiet=TRUE)
}
#> Selecting columns:
#>     (1)
#>     (2)
#>     (3) h25 [single cell]
#>     (4) hunamp [bulk]
#> Read 10 lines
#>        chr   pos   h25 hunamp
#>     <char> <int> <int>  <int>
#>  1:     22  1001     0     25
#>  2:     22  1002     3     28
#>  3:     22  1003     8     30
#>  4:     22  1004    12     31
#>  5:     22  1005    15     29
#>  6:     22  1006     9     30
#>  7:     22  1007     4     27
#>  8:     22  1008     0     26
#>  9:     22  1009    20     33
#> 10:     22  1010    30     35
#>      h25 hunamp
#>    <int>  <int>
#> 1:     8     30
#> 2:    12     31
#> 3:    15     29
#> 4:     9     30
#> [1] 41 41
#> [1] 1
#> GRanges object with 2 ranges and 0 metadata columns:
#>       seqnames    ranges strand
#>          <Rle> <IRanges>  <Rle>
#>   [1]       22 1003-1006      *
#>   [2]       22 1009-1010      *
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome; no seqlengths
```
