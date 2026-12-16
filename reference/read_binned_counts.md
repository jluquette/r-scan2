# Read binned read counts with GC content

Reads a table of read counts per genomic bin and joins it to the GC
content of each bin. The result is the input to the copy number and
amplification uniformity (MAPD) functions;
[`add_binned_counts()`](https://jluquette.github.io/r-scan2/reference/add_binned_counts.md)
calls it for the single cell and the bulk.

## Usage

``` r
read_binned_counts(bin.path, gc.path)
```

## Arguments

- bin.path:

  Path to the binned counts table, with columns `chr`, `start`, `end`
  and `count` (reads per bin).

- gc.path:

  Path to the GC content table, with columns `chr`, `start`, `end` and
  `GC` (fraction of G and C bases in the bin).

## Value

A
[data.table::data.table](https://rdrr.io/pkg/data.table/man/data.table.html)
with columns `chr`, `start`, `end`, `count` and `GC`, one row per bin.

## Details

Both files are bgzipped, tabix-indexed tables read with
[`read_tabix_data()`](https://jluquette.github.io/r-scan2/reference/read_tabix_data.md).
They must use the same bins. The join keeps every bin of the GC content
file, so bins missing from the count file get a count of `NA`.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other copy number (binned counts):
[`collapse_binned_counts()`](https://jluquette.github.io/r-scan2/reference/collapse_binned_counts.md),
[`compute_mapd()`](https://jluquette.github.io/r-scan2/reference/compute_mapd.md),
[`gc_correct()`](https://jluquette.github.io/r-scan2/reference/gc_correct.md),
[`mimic_ginkgo()`](https://jluquette.github.io/r-scan2/reference/mimic_ginkgo.md),
[`process_binned_counts()`](https://jluquette.github.io/r-scan2/reference/process_binned_counts.md),
[`segment_cbs()`](https://jluquette.github.io/r-scan2/reference/segment_cbs.md)

## Examples

``` r
bc <- read_binned_counts(
    bin.path=system.file("extdata", "legacy_tiny_sc_binned_counts.tab.gz", package="scan2"),
    gc.path=system.file("extdata", "legacy_tiny_gc_content_bins.tab.gz", package="scan2"))
head(bc)
#>       chr    start      end count       GC
#>    <char>    <int>    <int> <int>    <num>
#> 1:     22        0 16199761  1006 0.003882
#> 2:     22 16199761 16300002   465 0.428537
#> 3:     22 16300002 16343859   305 0.422966
#> 4:     22 16343859 16345144    24 0.361089
#> 5:     22 16345144 16347152    36 0.326693
#> 6:     22 16347152 16349466    68 0.345722
```
