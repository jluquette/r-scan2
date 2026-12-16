# Choose the resampled germline training sites

Selects, for SNVs and indels separately, a subset of germline training
sites whose distances to the nearest other training site match the
distances of somatic candidates to their nearest training site (see
[`resample_germline()`](https://jluquette.github.io/r-scan2/reference/resample_germline.md)),
and marks them in a `resampled.training.site` column. The SCAN2 pipeline
runs this once on the whole integrated table (in
[`make_integrated_table()`](https://jluquette.github.io/r-scan2/reference/make_integrated_table.md))
so that every cell uses the same set. Resampled sites are used to
estimate sensitivity and as the null sites of the CIGAR filters.

## Usage

``` r
gatk_resample_training_sites(gatk, M = 20, seed = 0)
```

## Arguments

- gatk:

  The integrated table: a
  [data.table::data.table](https://rdrr.io/pkg/data.table/man/data.table.html)
  with all site columns of the integrated table except
  `resampled.training.site`, then the sample columns. Modified by
  reference.

- M:

  Rejection sampling constant; larger values keep fewer sites. See
  [`resample_germline()`](https://jluquette.github.io/r-scan2/reference/resample_germline.md).

- seed:

  Random seed, for reproducible selection.

## Value

A list with elements `snv` and `indel`, each the result of
[`resample_germline()`](https://jluquette.github.io/r-scan2/reference/resample_germline.md).
`gatk` gains the logical column `resampled.training.site` (`FALSE` for
non-training sites), moved to the end of the site columns.

## Details

Training sites close to other training sites get better allele balance
estimates than typical somatic candidates, so using all of them would
overestimate sensitivity. As in legacy SCAN2, indels are resampled
against germline indel training sites, although the allele balance model
is fit only to SNPs; the effect is likely small.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other reading input tables:
[`annotate_gatk_counts()`](https://jluquette.github.io/r-scan2/reference/annotate_gatk.md),
[`chunked_fread()`](https://jluquette.github.io/r-scan2/reference/chunked_fread.md),
[`read_gatk_1sample()`](https://jluquette.github.io/r-scan2/reference/read_table_1sample.md),
[`read_tabix_header()`](https://jluquette.github.io/r-scan2/reference/read_tabix_data.md)

## Examples

``` r
if (nzchar(Sys.which("tabix"))) {
    path <- system.file("extdata", "legacy_tiny_integrated_table.tab.gz", package="scan2")
    inttab <- read_tabix_data(path)
    inttab[, resampled.training.site := NULL]   # choose them again
    details <- gatk_resample_training_sites(inttab, M=20, seed=0)
    print(inttab[training.site == TRUE, table(muttype, resampled.training.site)])
    head(details$snv$selection)
}
#>        resampled.training.site
#> muttype FALSE TRUE
#>   indel   150    4
#>   snv     734   41
#>   dist   ds         dh         u  keep
#> 1  683 0.00 0.09126984 0.8966972 FALSE
#> 2  310 0.04 0.06084656 0.2655087 FALSE
#> 3  163 0.00 0.05291005 0.3721239 FALSE
#> 4  163 0.00 0.05291005 0.5728534 FALSE
#> 5 2326 0.00 0.01851852 0.9082078 FALSE
#> 6   22 0.04 0.01058201 0.2016819 FALSE
```
