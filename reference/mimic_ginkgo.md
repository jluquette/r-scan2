# Integer copy numbers as Ginkgo assigns them

Assigns an integer copy number to each segment the way Ginkgo does for a
single cell without a reference: it picks the genome-wide ploidy whose
scaled segment ratios are closest to whole numbers.

## Usage

``` r
mimic_ginkgo(segmented.binned.counts, total.ploidies = seq(1.5, 6, by = 0.05))
```

## Arguments

- segmented.binned.counts:

  A
  [data.table::data.table](https://rdrr.io/pkg/data.table/man/data.table.html)
  from
  [`segment_cbs()`](https://jluquette.github.io/r-scan2/reference/segment_cbs.md),
  with columns `seg.id` and `ratio.gcnorm`. It is modified by reference.

- total.ploidies:

  Candidate genome-wide ploidies.

## Value

Invisibly, `segmented.binned.counts` with columns added by reference:
`garvin.seg` (normalized segment ratio), `garvin.seg.integer` (integer
copy number) and `garvin.ratio.gcnorm.ploidy` (bin ratio times the
chosen ploidy).

## Details

Each segment's ratio is the median `ratio.gcnorm` of its bins, divided
by the mean of these over all bins so that the mean is 1. For each
candidate ploidy, the segment ratios are multiplied by it and the sum of
squared differences from the nearest integers is computed; the ploidy
with the smallest sum is used. This relies on copy numbers in a single
cell being integers.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other copy number (binned counts):
[`collapse_binned_counts()`](https://jluquette.github.io/r-scan2/reference/collapse_binned_counts.md),
[`compute_mapd()`](https://jluquette.github.io/r-scan2/reference/compute_mapd.md),
[`gc_correct()`](https://jluquette.github.io/r-scan2/reference/gc_correct.md),
[`process_binned_counts()`](https://jluquette.github.io/r-scan2/reference/process_binned_counts.md),
[`read_binned_counts()`](https://jluquette.github.io/r-scan2/reference/read_binned_counts.md),
[`segment_cbs()`](https://jluquette.github.io/r-scan2/reference/segment_cbs.md)

## Examples

``` r
x <- example_scan2()
bc <- gc_correct(collapse_binned_counts(x@binned.counts$sc, n.bins=10))
#> Warning: collapsing to unique 'x' values
bc <- segment_cbs(bc, genome.string="hs37d5", method="garvin")
mimic_ginkgo(bc)
#>          chr    start      end count        GC      ratio ratio.gcnorm seg.id
#>       <char>    <int>    <int> <int>     <num>      <num>        <num>  <int>
#>    1:     22        0 16380858  2098 0.3541021 3.58191126   5.98835209      1
#>    2:     22 16380858 16525111   239 0.4084778 0.40955631   0.47252122      1
#>    3:     22 16525111 16644815   271 0.4399580 0.46416382   0.46974631      1
#>    4:     22 16644815 16854598   147 0.3210374 0.25255973   0.73776607      1
#>    5:     22 16854598 16865192    18 0.3453025 0.03242321   0.06276074      1
#>   ---                                                                        
#> 3254:     22 51159917 51169917   507 0.6039000 0.86689420   1.48295338     82
#> 3255:     22 51169917 51180419   577 0.5436016 0.98634812   0.93510135     82
#> 3256:     22 51180419 51194459   153 0.4692923 0.26279863   0.25319822     82
#> 3257:     22 51194459 51218332   946 0.4561157 1.61604096   1.41053094     82
#> 3258:     22 51218332 51304222   277 0.3818340 0.47440273   0.81951973     82
#>       ratio.gcnorm.segmented garvin.seg garvin.seg.integer
#>                        <num>      <num>              <num>
#>    1:              0.4678766  0.4426888                  2
#>    2:              0.4678766  0.4426888                  2
#>    3:              0.4678766  0.4426888                  2
#>    4:              0.4678766  0.4426888                  2
#>    5:              0.4678766  0.4426888                  2
#>   ---                                                     
#> 3254:              0.8191502  0.8058502                  4
#> 3255:              0.8191502  0.8058502                  4
#> 3256:              0.8191502  0.8058502                  4
#> 3257:              0.8191502  0.8058502                  4
#> 3258:              0.8191502  0.8058502                  4
#>       garvin.ratio.gcnorm.ploidy
#>                            <num>
#>    1:                 26.6481668
#>    2:                  2.1027194
#>    3:                  2.0903711
#>    4:                  3.2830590
#>    5:                  0.2792853
#>   ---                           
#> 3254:                  6.5991425
#> 3255:                  4.1612010
#> 3256:                  1.1267321
#> 3257:                  6.2768627
#> 3258:                  3.6468628
table(bc$garvin.seg.integer)
#> 
#>    0    1    2    3    4    5    6    7    8    9   10   11   12   13   18   19 
#>   16  147  259  716  492 1102  141  162   84   48   36    7   22    4    6   16 
```
