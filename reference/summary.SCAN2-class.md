# The summary of a SCAN2 analysis

A `summary.SCAN2` object is a compact version of a
[SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
object, many times smaller. It keeps the calls, the burden and
sensitivity estimates and enough of the site table and model data to
plot and compare cells, so it is the object to keep and share for most
analyses. Make one with
[summary()](https://jluquette.github.io/r-scan2/reference/make_summary_scan2.md)
and read saved ones with
[`load_summary()`](https://jluquette.github.io/r-scan2/reference/load_summary.md).

## Usage

``` r
# S4 method for class 'summary.SCAN2'
show(object)
```

## Arguments

- object:

  A `summary.SCAN2` object.

## Details

Each slot holds the result of one `summarize_*()` function (see
[`summarize_gatk()`](https://jluquette.github.io/r-scan2/reference/summarize_gatk.md)
and
[`summarize_call_mutations_and_mutburden()`](https://jluquette.github.io/r-scan2/reference/summarize_call_mutations_and_mutburden.md)).
A slot whose part of the analysis was not run holds a list of `NULL`s,
sometimes with a `message`. Large tables are stored compressed as raw
vectors; read them with
[`decompress_dt()`](https://jluquette.github.io/r-scan2/reference/compress_dt.md),
[`decompress_spatial_sens()`](https://jluquette.github.io/r-scan2/reference/compress_spatial_sens.md)
and
[`decompress_spatial_training()`](https://jluquette.github.io/r-scan2/reference/compress_spatial_sens.md).
Distributions are stored as frequency tables made by
[`approxify()`](https://jluquette.github.io/r-scan2/reference/approxify.md).

Printing a summary object currently shows nothing.

## Slots

- `package.version,pipeline.version,config,region,analysis.regions,genome.string,genome.seqinfo,single.cell,bulk,sex,amplification`:

  Copied from the
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  object.

- `mapd`:

  Amplification uniformity: `canonical.mapd` and a table of `mapds` at
  several bin sizes. See
  [`summarize_mapd()`](https://jluquette.github.io/r-scan2/reference/summarize_gatk.md).

- `binned.counts`:

  List (`sc`, `bulk`) of GC-corrected, segmented copy number tables in
  100-fold collapsed bins.

- `depth.profile`:

  List of the compressed depth tables (`dptab`, `dptabs.sex`),
  `clamp.dp` and `mean.coverage`.

- `gatk.info`:

  List with `nrows`, the number of rows of the full site table.

- `gatk.calls`:

  Uncompressed table of the called and rescued sites and rescue
  candidates, with all columns.

- `gatk.shared`:

  Compressed table of candidate sites seen in more than one cell, with a
  few columns; for comparing cells.

- `gatk`:

  Compressed subset of the site table with all columns: somatic
  candidates, nearby germline training sites and resampled training
  sites.

- `training.data`:

  Numbers of germline training sites and the approximate allele balance
  covariance between neighbouring sites.

- `ab.fits`:

  List with the allele balance model parameters (`params`).

- `ab.distn`:

  Approximate distributions of `af`, `gp.mu` and `gp.sd` at all sites
  and at training sites.

- `mut.models`:

  Approximate distributions of the model p-values at training SNPs and
  indels.

- `static.filters`:

  Static filter parameters and counts of candidates passing them.

- `cigar.data`:

  List (`snv`, `indel`) of the CIGAR score cutoffs.

- `fdr.prior.data`:

  List (`snv`, `indel`, `mode`) of the FDR prior data.

- `call.mutations.and.mutburden`:

  Call counts and burdens over a grid of calling parameters. See
  [`summarize_call_mutations_and_mutburden()`](https://jluquette.github.io/r-scan2/reference/summarize_call_mutations_and_mutburden.md).

- `spatial.sensitivity`:

  Sensitivity models, their assessment, burden estimates and the
  compressed 1 kb sensitivity profile.

- `mutsig.rescue`:

  Results of mutation signature-based rescue, or `NULL`.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other summary objects:
[`approxify()`](https://jluquette.github.io/r-scan2/reference/approxify.md),
[`compress_dt()`](https://jluquette.github.io/r-scan2/reference/compress_dt.md),
[`compress_spatial_sens()`](https://jluquette.github.io/r-scan2/reference/compress_spatial_sens.md),
[`filter_gatk_potentially_shared()`](https://jluquette.github.io/r-scan2/reference/summarize_gatk.md),
[`load_summary()`](https://jluquette.github.io/r-scan2/reference/load_summary.md),
[`quantize_raw1()`](https://jluquette.github.io/r-scan2/reference/quantize_raw1.md),
[`summarize_call_mutations_and_mutburden()`](https://jluquette.github.io/r-scan2/reference/summarize_call_mutations_and_mutburden.md),
[`summary,SCAN2-method`](https://jluquette.github.io/r-scan2/reference/make_summary_scan2.md)

## Examples

``` r
s <- example_scan2(summary=TRUE)
s@single.cell
#> [1] "h25"
s@mapd$canonical.mapd
#> [1] 0.7125224
str(s@training.data$n.sites)
#> List of 2
#>  $ hsnps  : int 775
#>  $ hindels: int 154
head(decompress_dt(s@gatk)[, .(chr, pos, refnt, altnt, muttype, pass)])
#>       chr      pos  refnt  altnt muttype   pass
#>    <char>    <int> <char> <char>  <char> <lgcl>
#> 1:     22 30008461      G      A     snv  FALSE
#> 2:     22 30015375      T  TTTTG   indel  FALSE
#> 3:     22 30015574      T     TG   indel  FALSE
#> 4:     22 30016513     AG      A   indel  FALSE
#> 5:     22 30047891      C      G     snv  FALSE
#> 6:     22 30049432     CA      C   indel  FALSE
```
