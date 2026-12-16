# Read the columns of one sample from a multi-sample table

Reads a tabix-indexed table with one block of columns per sample,
keeping only the site columns and the three columns of one sample. This
keeps memory low in projects with tens to hundreds of cells.
`read_gatk_1sample()` reads a raw GATK table (as made by the SCAN2
pipeline from HaplotypeCaller output); `read_integrated_table_1sample()`
reads the integrated table made by
[`make_integrated_table()`](https://jluquette.github.io/r-scan2/reference/make_integrated_table.md).

## Usage

``` r
read_gatk_1sample(path, sample.id, region = NULL, quiet = FALSE)

read_integrated_table_1sample(path, sample.id, region = NULL, quiet = FALSE)

read_table_1sample(path, sample.id, meta.cols, region = NULL, quiet = FALSE)
```

## Arguments

- path:

  Path to the bgzipped, tabix-indexed table.

- sample.id:

  Name of the sample whose columns are read.

- region:

  A
  [GenomicRanges::GRanges](https://rdrr.io/pkg/GenomicRanges/man/GRanges-class.html)
  with a single interval to read, or `NULL` for the whole file.

- quiet:

  If `FALSE`, print which columns are read.

- meta.cols:

  Named character vector of the site columns' types (as for
  `colClasses`), in file order.

## Value

A
[data.table::data.table](https://rdrr.io/pkg/data.table/man/data.table.html)
of the site columns, then the sample's genotype column (named
`sample.id`) and its read counts `scref` and `scalt`.

## Details

The table's first `length(meta.cols)` columns are site columns. Each
sample then has three columns: its genotype string, named by the sample,
followed by its ref and alt read counts. The raw GATK table has 5 site
columns (`chr`, `pos`, `dbsnp`, `refnt`, `altnt`); the integrated table
has 28, from `chr` to `resampled.training.site`. Reading a `region`
needs the `tabix` command line tool; without a region the whole file is
read with `gunzip`.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other reading input tables:
[`annotate_gatk_counts()`](https://jluquette.github.io/r-scan2/reference/annotate_gatk.md),
[`chunked_fread()`](https://jluquette.github.io/r-scan2/reference/chunked_fread.md),
[`gatk_resample_training_sites()`](https://jluquette.github.io/r-scan2/reference/gatk_resample_training_sites.md),
[`read_tabix_header()`](https://jluquette.github.io/r-scan2/reference/read_tabix_data.md)

## Examples

``` r
if (nzchar(Sys.which("tabix"))) {
    f <- function(name) system.file("extdata", name, package="scan2")
    region <- GenomicRanges::GRanges("22", IRanges::IRanges(30000000, 30100000))
    print(read_gatk_1sample(f("legacy_tiny_mmq60.tab.gz"), sample.id="h25",
        region=region, quiet=TRUE))
    tab <- read_integrated_table_1sample(f("legacy_tiny_integrated_table.tab.gz"),
        sample.id="h25", region=region, quiet=TRUE)
    names(tab)
}
#>         chr      pos      dbsnp  refnt  altnt    h25 scref scalt
#>      <char>    <int>     <char> <char> <char> <char> <int> <int>
#>   1:     22 30001447 rs67884471      G      A    0/1    12    12
#>   2:     22 30002130  rs2348683      G      A    0/1    10    10
#>   3:     22 30002440  rs9614004      T      G    0/1    18     9
#>   4:     22 30002602 rs79825041     AT      A    0/1    11    13
#>   5:     22 30002603  rs9614005      T      G    0/1    13    11
#>  ---                                                            
#> 132:     22 30097039  rs2530681      C      G    0/1    18     3
#> 133:     22 30097258  rs9614030      G      C    0/1     3    12
#> 134:     22 30098278 rs35805342      T    TGA    0/0    14     1
#> 135:     22 30098348  rs2159189      G      A    0/1    20     2
#> 136:     22 30099874          .      T      C    1/1     0     8
#>  [1] "chr"                     "pos"                    
#>  [3] "dbsnp"                   "refnt"                  
#>  [5] "altnt"                   "bulk.gt"                
#>  [7] "bref"                    "balt"                   
#>  [9] "bulk.dp"                 "bulk.af"                
#> [11] "bulk.binom.prob"         "tref"                   
#> [13] "talt"                    "tcells"                 
#> [15] "muttype"                 "mutsig"                 
#> [17] "balt.lowmq"              "phased.gt"              
#> [19] "training.site"           "nalleles"               
#> [21] "unique.donors"           "unique.cells"           
#> [23] "unique.bulks"            "max.out"                
#> [25] "sum.out"                 "sum.bulk"               
#> [27] "somatic.candidate"       "resampled.training.site"
#> [29] "h25"                     "scref"                  
#> [31] "scalt"                  
```
