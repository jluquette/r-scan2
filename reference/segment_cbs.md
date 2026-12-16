# Segment binned read depth with circular binary segmentation

Splits each chromosome into segments of constant copy number with
[`DNAcopy::segment()`](https://rdrr.io/pkg/DNAcopy/man/segment.html),
using the settings of a published single cell copy number pipeline.
scan2 uses it as a diagnostic of amplification quality, not to call copy
number changes.

## Usage

``` r
segment_cbs(
  binned.counts,
  genome.string,
  method = c("baslan", "baslan_mod", "garvin")
)
```

## Arguments

- binned.counts:

  A
  [data.table::data.table](https://rdrr.io/pkg/data.table/man/data.table.html)
  of binned counts with columns `chr`, `start` and `ratio.gcnorm` (see
  [`gc_correct()`](https://jluquette.github.io/r-scan2/reference/gc_correct.md)),
  sorted by genome position. It is modified by reference.

- genome.string:

  Genome string, `"hs37d5"`, `"hg38"` or `"mm10"`; sets the chromosome
  order.

- method:

  Preset of segmentation parameters, see Details.

## Value

`binned.counts`, with the columns `seg.id` (segment number) and
`ratio.gcnorm.segmented` (the segment's mean ratio) added by reference.

## Details

The `log2(ratio.gcnorm)` values are smoothed with
[`DNAcopy::smooth.CNA()`](https://rdrr.io/pkg/DNAcopy/man/smooth.CNA.html)
and segmented. Chromosomes are ordered as in the genome (autosomes, then
sex chromosomes). The random seed is fixed, so results are reproducible.
The presets are:

|  |  |  |  |  |  |  |
|----|----|----|----|----|----|----|
| method | Source | alpha | nperm | undo.splits | min.width | seed |
| `baslan` | Baslan et al. 2012 Nat Protoc | 0.05 | 1000 | `sdundo`, 1 SD | 5 | 25 |
| `baslan_mod` | Baslan with a lower alpha, from the lab's MAPD scripts | 0.02 | 1000 | `sdundo`, 1 SD | 5 | 25 |
| `garvin` | Ginkgo, Garvin et al. 2015 Nat Methods | 0.01 | 10000 | `none` | 5 | 1 |

The `garvin` values other than `min.width` are copies of the DNAcopy
defaults at the time, which may since have changed.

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
[`read_binned_counts()`](https://jluquette.github.io/r-scan2/reference/read_binned_counts.md)

## Examples

``` r
x <- example_scan2()
bc <- gc_correct(collapse_binned_counts(x@binned.counts$sc, n.bins=10))
#> Warning: collapsing to unique 'x' values
bc <- segment_cbs(bc, genome.string="hs37d5", method="garvin")
length(unique(bc$seg.id))
#> [1] 82
```
