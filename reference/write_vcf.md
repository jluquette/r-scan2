# Write SCAN2 results as a VCF file

Writes the sites of a SCAN2 analysis to a VCF (version 4.4) with one
column for the single cell and one for the matched bulk. Use it to share
calls or to load them into other variant tools.

## Usage

``` r
helper_vcf_header(object, ref.genome)

helper_build_info_string(gatk)

write_vcf(
  object,
  file,
  gatktab = dat(object),
  simple.filters = FALSE,
  overwrite = FALSE,
  config = object@config
)

# S4 method for class 'SCAN2'
write_vcf(
  object,
  file,
  gatktab = dat(object),
  simple.filters = FALSE,
  overwrite = FALSE,
  config = object@config
)

# S4 method for class 'summary.SCAN2'
write_vcf(
  object,
  file,
  gatktab = dat(object),
  simple.filters = FALSE,
  overwrite = FALSE,
  config = object@config
)

helper_write_vcf(
  gatktab,
  file,
  header,
  target.fdr,
  genome.string,
  simple.filters = FALSE,
  overwrite = FALSE
)
```

## Arguments

- object:

  A
  [SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  or
  [summary.SCAN2](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)
  object with mutations called.

- ref.genome:

  Path to the reference FASTA. Its index (`<ref.genome>.fai`) must
  exist; it lists the contigs.

- gatk:

  A site table (the same form as `gatktab`).

- file:

  Output path. `NULL` returns the VCF rows as a data.table instead;
  `"/dev/stdout"` writes to standard output.

- gatktab:

  Site table to write; by default `dat(object)`.

- simple.filters:

  If `TRUE`, report the hard filters as one `hard.filters` reason in the
  FILTER column.

- overwrite:

  If `FALSE`, stop when `file` already exists.

- config:

  Analysis configuration; only `config$ref`, the reference FASTA path,
  is used. Defaults to the object's configuration.

- header:

  Header lines to write first, such as from `helper_vcf_header()`. Not
  used when `file=NULL`.

- target.fdr:

  Target FDR for the FILTER column.

- genome.string:

  Genome, e.g. `"hs37d5"`; sets the contig order.

## Value

With `file=NULL`, a data.table with one row per site and columns `chr`,
`pos`, `dbsnp`, `refnt`, `altnt`, `qual`, `filter`, `info`, `format`,
`sc` and `bulk`. Otherwise called to write the file; the return value is
not meaningful. `helper_vcf_header()` returns a character vector of
header lines, ending with the `#CHROM` line.
`helper_build_info_string()` returns a character vector, one INFO string
per row.

## Details

Every row of `gatktab` is written, not only the calls: by default all
sites in
[`dat()`](https://jluquette.github.io/r-scan2/reference/dat.md), sorted
in the reference's contig order. Calls (VAF based or signature rescued)
get genotype `0/1` in the single cell, all other sites `./.`. The FILTER
column is `PASS`, `RESCUE` or the list of failed filters from
[`compute_filter_reasons()`](https://jluquette.github.io/r-scan2/reference/compute_filter_reasons.md),
at the target FDR used for the calls (from `call.mutations` for a
[SCAN2](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
object, from the stored summary for a
[summary.SCAN2](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)
object). With `simple.filters=TRUE` the hard filters are reported as one
`hard.filters` reason. The ID column holds the dbSNP ID and QUAL is `.`.

INFO fields: `MSC` (mutation signature channel), `BALT_LOWMQ` (bulk alt
reads at low mapping quality), `DB` (dbSNP site) and `TS` (germline
training site). FORMAT fields for the single cell: `GT`, `DP`, `AD`,
`AF`, `AB` and `ABSD` (allele balance estimate and its standard
deviation), `ABC` (allele balance consistency, -log10 p-value), `PAA`
and `AA` (pre-amplification and amplification artifact scores, -log10
FDR), `GQ` (the smaller of `PAA` and `AA`) and `SC` (1 if a somatic
candidate). For the bulk, `GT` (phased when known), `DP`, `AD` and `AF`;
the remaining fields are `.`. The header documents every field and
filter.

The header needs the reference FASTA index (`<config$ref>.fai`). Rows
are sorted in the genome's contig order (see
[`genome_string_to_seqinfo_object()`](https://jluquette.github.io/r-scan2/reference/genome_string_to_seqinfo_object.md)).
With `file=NULL` nothing is written and the header is not built, so no
FASTA is needed.

`helper_write_vcf()` writes a site table with a given header.
`helper_vcf_header()` builds the header lines and
`helper_build_info_string()` the INFO column.

## Note

This help page was drafted with AI assistance (Claude, by Anthropic)
from the scan2 source code and its comments, and reviewed by the package
author.

## See also

Other file writing:
[`write_integrated_table()`](https://jluquette.github.io/r-scan2/reference/write_integrated_table.md)

## Examples

``` r
s <- example_scan2(summary=TRUE)
helper_build_info_string(dat(s)[1:3])
#> [1] "MSC=GCG:C>T;BALT_LOWMQ=22;DB;TS"   "MSC=4:Ins:R:5;BALT_LOWMQ=12;DB;TS"
#> [3] "MSC=1:Ins:C:4;BALT_LOWMQ=17;DB;TS"
v <- write_vcf(s, file=NULL)
v[1:3, .(chr, pos, filter, info)]
#>      chr      pos                                                   filter
#>    <ord>    <int>                                                   <char>
#> 1:    22 30008461 pre.amplification.artifact;bulk.lowmq;max.bulk.alt;dbsnp
#> 2:    22 30015375 pre.amplification.artifact;bulk.lowmq;max.bulk.alt;dbsnp
#> 3:    22 30015574 pre.amplification.artifact;bulk.lowmq;max.bulk.alt;dbsnp
#>                                 info
#>                               <char>
#> 1:   MSC=GCG:C>T;BALT_LOWMQ=22;DB;TS
#> 2: MSC=4:Ins:R:5;BALT_LOWMQ=12;DB;TS
#> 3: MSC=1:Ins:C:4;BALT_LOWMQ=17;DB;TS
if (FALSE) { # \dontrun{
# Writing a file needs the reference FASTA and its .fai index
x <- example_scan2()
write_vcf(x, file="h25.vcf", config=list(ref="/path/to/hs37d5.fa"))
} # }
```
