# Annotate a raw GATK table for the integrated table

These functions add the site annotations of the integrated table, one
step each, to the site columns of a raw GATK table. They are the steps
of
[`make_integrated_table()`](https://jluquette.github.io/r-scan2/reference/make_integrated_table.md),
run in this order on each chunk of the genome:

## Usage

``` r
annotate_gatk_counts(
  gatk.meta,
  gatk,
  bulk.sample,
  sc.samples,
  legacy = FALSE,
  quiet = FALSE
)

annotate_gatk(gatk)

annotate_gatk_lowmq(gatk, path, bulk, region, quiet = FALSE)

annotate_gatk_phasing(
  gatk,
  phasing.path,
  region,
  haploid.chroms,
  quiet = FALSE
)

annotate_gatk_panel(gatk, panel.path, region = NULL, quiet = FALSE)

annotate_gatk_candidate_loci(
  gatk,
  snv.min.bulk.dp,
  snv.max.bulk.alt,
  snv.max.bulk.af,
  snv.max.bulk.binom.prob,
  indel.min.bulk.dp,
  indel.max.bulk.alt,
  indel.max.bulk.af,
  indel.max.bulk.binom.prob,
  mode = c("new", "legacy")
)
```

## Arguments

- gatk.meta:

  The site columns of a GATK table (a
  [data.table::data.table](https://rdrr.io/pkg/data.table/man/data.table.html)).

- gatk:

  For `annotate_gatk_counts()`, the sample columns of the same GATK
  table, three per sample (genotype, ref, alt). For the other functions,
  the site table being annotated.

- bulk.sample:

  Name of the matched bulk sample.

- sc.samples:

  Names of the single cells analyzed.

- legacy:

  If `TRUE`, count all samples but the bulk as single cells.

- quiet:

  If `FALSE`, report the columns selected or lines read.

- path:

  Path to the low mapping quality GATK table.

- bulk:

  Name of the bulk sample in that table.

- region:

  A
  [GenomicRanges::GRanges](https://rdrr.io/pkg/GenomicRanges/man/GRanges-class.html)
  with a single interval to read. `annotate_gatk_panel()` also accepts
  `NULL` for the whole file.

- phasing.path:

  Path to the bgzipped, tabix-indexed phasing table, with 5 columns:
  chromosome (named `chr`), position, ref, alt and phased genotype
  (`0|1`, `1|0`, `1|1` or `./.`).

- haploid.chroms:

  Names of the chromosomes that are haploid in this individual (see
  [`haploid_chroms()`](https://jluquette.github.io/r-scan2/reference/haploid_chroms.md)).

- panel.path:

  Path to the bgzipped, tabix-indexed cross-sample panel, or `NULL`.

- snv.min.bulk.dp, indel.min.bulk.dp:

  Minimum bulk depth.

- snv.max.bulk.alt, indel.max.bulk.alt:

  Maximum bulk alt reads.

- snv.max.bulk.af, indel.max.bulk.af:

  Maximum bulk VAF (1 disables the filter).

- snv.max.bulk.binom.prob, indel.max.bulk.binom.prob:

  Maximum `bulk.binom.prob` (1 disables the filter).

- mode:

  `"new"` or `"legacy"` candidate definition.

## Value

All are called for their side effect on the site table.
`annotate_gatk_counts()`, `annotate_gatk_phasing()` and
`annotate_gatk_candidate_loci()` return it; the others return it or
`NULL` invisibly. `annotate_gatk_phasing()` stops if the phasing table
does not have 5 columns or has other genotypes.

## Details

1.  `annotate_gatk_counts()`: bulk genotype and read counts, and the
    total single cell read counts.

2.  `annotate_gatk()`: mutation type and mutation signature channel.

3.  `annotate_gatk_lowmq()`: bulk alt reads at low mapping quality.

4.  `annotate_gatk_phasing()`: phased genotype and germline training
    sites.

5.  `annotate_gatk_panel()`: cross-sample panel counts.

6.  `annotate_gatk_candidate_loci()`: somatic candidate sites.

All modify the site table `gatk.meta` (or `gatk`) by reference.

`annotate_gatk_counts()` takes the bulk's genotype, ref and alt counts
from its sample columns and adds `bulk.gt`, `bref`, `balt`, `bulk.dp`,
`bulk.af` and `bulk.binom.prob`, the one-sided binomial probability of
so few bulk alt reads at 50% VAF (small for a mosaic in the bulk). It
then sums ref and alt reads over the single cells into `tref` and
`talt`, and counts cells with any alt read in `tcells`. With
`legacy=TRUE`, as in SCAN-SNV, every sample but the bulk counts as a
single cell, which misbehaves when extra cells or bulks were genotyped
together.

`annotate_gatk()` sets the table's key to `chr`, `pos`, `refnt`, `altnt`
(which sorts it), adds `muttype` (`"snv"` if both alleles are one base,
else `"indel"`) and converts the table's `mutsig` column to scan2's
labels, moving it after `muttype`. The raw GATK table must have `mutsig`
as its sixth column, after `altnt`: the channels written by the
[bcftools +mutsigs
plugin](https://github.com/jluquette/bcftools-mutsigs), which match
SigProfilerMatrixGenerator. SNVs get their SBS96 channel (`G[C>T]T`
becomes `GCT:C>T`), indels their ID83 channel (`1_Del_C_0` becomes
`1:Del:C:0`) and sites without one (`.`) get `NA`.

`annotate_gatk_lowmq()` adds `balt.lowmq`, the bulk alt read count from
a GATK table made with a low minimum mapping quality. Sites not in that
table get `NA`.

`annotate_gatk_phasing()` adds `phased.gt` from a phasing table and
`training.site`: germline SNPs that train the allele balance model.
These are the phased hets (`0|1`, `1|0`) on diploid chromosomes and
phased homozygous sites (`1|1`) on haploid chromosomes, with a bulk
genotype. The join assumes phasing was restricted to biallelic sites.

`annotate_gatk_panel()` joins the cross-sample panel's `nalleles`,
`unique.donors`, `unique.cells`, `unique.bulks`, `max.out`, `sum.out`
and `sum.bulk` by chromosome and position only, since sites that are
biallelic in one sample are often multiallelic across many. Without a
panel, all are 0, which cannot occur in real panel data.

`annotate_gatk_candidate_loci()` adds `somatic.candidate`, for sites
that pass the filters that do not depend on a particular single cell. In
`"new"` mode a candidate has, for its mutation type, at most
`max.bulk.alt` bulk alt reads (also at low mapping quality), bulk depth
at least `min.bulk.dp`, `bulk.af` and `bulk.binom.prob` at most their
maximums, a bulk genotype of `0/0` unless the bulk filters allow bulk
support, at least 2 alt reads across single cells, no dbSNP ID, and no
phasing information (so population SNPs missing from dbSNP are
excluded). In `"legacy"` mode, as in the original SCAN2: at most
`max.bulk.alt` bulk alt reads, bulk genotype `0/0`, no dbSNP ID and at
least 2 alt reads.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other reading input tables:
[`chunked_fread()`](https://jluquette.github.io/r-scan2/reference/chunked_fread.md),
[`gatk_resample_training_sites()`](https://jluquette.github.io/r-scan2/reference/gatk_resample_training_sites.md),
[`read_gatk_1sample()`](https://jluquette.github.io/r-scan2/reference/read_table_1sample.md),
[`read_tabix_header()`](https://jluquette.github.io/r-scan2/reference/read_tabix_data.md)

## Examples

``` r
if (nzchar(Sys.which("tabix"))) {
    f <- function(...) system.file("extdata", paste0("legacy_tiny_", ...), package="scan2")
    region <- GenomicRanges::GRanges("22", IRanges::IRanges(30000000, 31999999))
    gatk <- read_tabix_data(f("mmq60.tab.gz"), region=region,
        colClasses=list(character=c("chr", "refnt", "altnt"), integer="pos"))
    sites <- gatk[, 1:6]
    samples <- gatk[, -(1:6)]
    annotate_gatk_counts(sites, samples, bulk.sample="hunamp", sc.samples="h25", quiet=TRUE)
    annotate_gatk(sites)
    annotate_gatk_lowmq(sites, path=f("mmq1.tab.gz"), bulk="hunamp", region=region, quiet=TRUE)
    annotate_gatk_phasing(sites, phasing.path=f("phase_info.tab.gz"), region=region,
        haploid.chroms=NULL, quiet=TRUE)
    annotate_gatk_panel(sites, panel.path=f("cross_sample_panel.tab.gz"), region=region,
        quiet=TRUE)
    annotate_gatk_candidate_loci(sites,
        snv.min.bulk.dp=11, snv.max.bulk.alt=0, snv.max.bulk.af=1, snv.max.bulk.binom.prob=1,
        indel.min.bulk.dp=11, indel.max.bulk.alt=0, indel.max.bulk.af=1,
        indel.max.bulk.binom.prob=1)
    sites[, .N, by=.(muttype, training.site, somatic.candidate)]
}
#>    muttype training.site somatic.candidate     N
#>     <char>        <lgcl>            <lgcl> <int>
#> 1:     snv          TRUE             FALSE   775
#> 2:   indel          TRUE             FALSE   154
#> 3:   indel         FALSE             FALSE   433
#> 4:     snv         FALSE             FALSE  1063
#> 5:   indel         FALSE              TRUE     8
#> 6:     snv         FALSE              TRUE    17
```
