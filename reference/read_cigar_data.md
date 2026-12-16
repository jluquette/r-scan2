# Read a table of CIGAR operation counts

Reads the per-site counts of CIGAR operations made by the SCAN2 pipeline
from one BAM (single cell or bulk). Used by
[`add_cigar_data()`](https://jluquette.github.io/r-scan2/reference/add_cigar_data.md).

## Usage

``` r
read_cigar_data(path, region, quiet = FALSE)
```

## Arguments

- path:

  Path to the table.

- region:

  A
  [GenomicRanges::GRanges](https://rdrr.io/pkg/GenomicRanges/man/GRanges-class.html)
  with a single interval to read, or `NULL` for the whole file.

- quiet:

  If `FALSE`, print the file name and number of lines read.

## Value

A
[data.table::data.table](https://rdrr.io/pkg/data.table/man/data.table.html)
with the 7 columns above.

## Details

The table must be bgzipped and tabix-indexed, with 7 columns: `chr`,
`pos`, `M.cigars`, `ID.cigars`, `HS.cigars`, `other.cigars` and
`dp.cigars`. Reading a `region` needs the `tabix` command line tool.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other cigar filters:
[`cigar_emp_score()`](https://jluquette.github.io/r-scan2/reference/cigar_emp_score.md),
[`cigar_get_null_sites()`](https://jluquette.github.io/r-scan2/reference/cigar_get_null_sites.md),
[`compute_cigar_scores()`](https://jluquette.github.io/r-scan2/reference/compute_cigar_scores.md)

## Examples

``` r
if (nzchar(Sys.which("tabix"))) {
    path <- system.file("extdata", "legacy_tiny_sc_combined_4_files_cigars.tab.gz",
        package="scan2")
    region <- GenomicRanges::GRanges("22", IRanges::IRanges(30000000, 30200000))
    read_cigar_data(path, region=region)
}
#> Importing CIGAR stats from /home/runner/work/_temp/Library/scan2/extdata/legacy_tiny_sc_combined_4_files_cigars.tab.gz 
#> Read 7 lines
#>       chr      pos M.cigars ID.cigars HS.cigars other.cigars dp.cigars
#>    <char>    <int>    <int>     <int>     <int>        <int>     <int>
#> 1:     22 30047891       34         1         0            0        33
#> 2:     22 30121648       61         0         3            0        61
#> 3:     22 30159281      101        34        25            0        67
#> 4:     22 30169109       96        24        14            0        72
#> 5:     22 30173387      108        26        10            0        82
#> 6:     22 30186759       67         0         4            0        67
#> 7:     22 30196755       75        10         4            0        65
```
