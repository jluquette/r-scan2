# Wrappers and expected formats for read_table_1sample
gatk.meta.cols <- c(
    chr='character',
    pos='integer',
    dbsnp='character',
    refnt='character',
    altnt='character'
)
#' @rdname read_table_1sample
#' @export
read_gatk_1sample <- function(path, sample.id, region=NULL, quiet=FALSE) {
    read_table_1sample(path=path, sample.id=sample.id, region=region,
        meta.cols=gatk.meta.cols, quiet=quiet)
}

integrated.table.meta.cols <- c(
    chr='character',
    pos='integer',
    dbsnp='character',
    refnt='character',
    altnt='character',
    bulk.gt='character',
    bref='integer',
    balt='integer',
    bulk.dp='integer',
    bulk.af='numeric',
    bulk.binom.prob='numeric',
    tref='integer',
    talt='integer',
    tcells='integer',
    muttype='character',
    mutsig='character',
    balt.lowmq='integer',
    phased.gt='character',
    training.site='logical',
    nalleles='integer',
    unique.donors='integer',
    unique.cells='integer',
    unique.bulks='integer',
    max.out='integer',
    sum.out='integer',
    sum.bulk='integer',
    somatic.candidate='logical',
    resampled.training.site='logical'
)
#' @rdname read_table_1sample
#' @export
read_integrated_table_1sample <- function(path, sample.id, region=NULL, quiet=FALSE) {
    read_table_1sample(path=path, sample.id=sample.id, region=region,
        meta.cols=integrated.table.meta.cols, quiet=quiet)
}


# Some extra work to make sure we only read in the part of the
# table relevant to one sample. Otherwise, memory can become
# an issue for projects with 10s-100s of cells.
#
# meta.cols - columns that should be read in addition to columns
#             specific to `sample.id`.
#
# region can be a GRanges object with a single interval to read only
# a subset of the GATK table. The table is tabix indexed, so this can
# be done quickly.

#' Read the columns of one sample from a multi-sample table
#'
#' Reads a tabix-indexed table with one block of columns per sample, keeping
#' only the site columns and the three columns of one sample. This keeps
#' memory low in projects with tens to hundreds of cells.
#' `read_gatk_1sample()` reads a raw GATK table (as made by the SCAN2
#' pipeline from HaplotypeCaller output); `read_integrated_table_1sample()`
#' reads the integrated table made by [make_integrated_table()].
#'
#' The table's first `length(meta.cols)` columns are site columns. Each
#' sample then has three columns: its genotype string, named by the sample,
#' followed by its ref and alt read counts. The raw GATK table has 5 site
#' columns (`chr`, `pos`, `dbsnp`, `refnt`, `altnt`); the integrated table
#' has 28, from `chr` to `resampled.training.site`. Reading a `region` needs
#' the `tabix` command line tool; without a region the whole file is read
#' with `gunzip`.
#'
#' @param path Path to the bgzipped, tabix-indexed table.
#' @param sample.id Name of the sample whose columns are read.
#' @param meta.cols Named character vector of the site columns' types (as
#'   for `colClasses`), in file order.
#' @param region A [GenomicRanges::GRanges] with a single interval to read,
#'   or `NULL` for the whole file.
#' @param quiet If `FALSE`, print which columns are read.
#' @return A [data.table::data.table] of the site columns, then the sample's
#'   genotype column (named `sample.id`) and its read counts `scref` and
#'   `scalt`.
#' @family reading input tables
#' @keywords internal
#' @template ai-note
#' @export
#' @examples
#' if (nzchar(Sys.which("tabix"))) {
#'     f <- function(name) system.file("extdata", name, package="scan2")
#'     region <- GenomicRanges::GRanges("22", IRanges::IRanges(30000000, 30100000))
#'     print(read_gatk_1sample(f("legacy_tiny_mmq60.tab.gz"), sample.id="h25",
#'         region=region, quiet=TRUE))
#'     tab <- read_integrated_table_1sample(f("legacy_tiny_integrated_table.tab.gz"),
#'         sample.id="h25", region=region, quiet=TRUE)
#'     names(tab)
#' }
read_table_1sample <- function(path, sample.id, meta.cols, region=NULL, quiet=FALSE) {
    if (!quiet) cat("Importing GATK table..\n")

    n.meta.cols <- length(meta.cols)

    # Step 1: just get the header and detect the columns corresponding to sample.id
    tf <- Rsamtools::TabixFile(path)
    open(tf)
    header <- read_tabix_header(tf)
    close(tf)
    col.strings <- strsplit(header, '\t')[[1]]
    tot.cols <- length(col.strings)
    sample.idx <- which(col.strings == sample.id)

    if (!quiet) {
        cat("Selecting columns:\n")
        for (i in seq_along(col.strings)) {
            if (i <= n.meta.cols) {
                cat(sprintf("    (%d)", i), col.strings[i], '\n')
            } else if (any(i == sample.idx + 0:2)) {
                cat(sprintf("    (%d)", i), col.strings[i], '[single cell]\n')
            }
        }
    }
    
    # Step 2: really read the tables in, but only the relevant columns
    cols.to.read <- rep("NULL", tot.cols)
    cols.to.read[1:n.meta.cols] <- meta.cols

    # Read 3 columns for the single cell, 3 columns for bulk
    cols.to.read[sample.idx + 0:2] <- c('character', 'integer', 'integer')

    gatk <- read_tabix_data(path=path, region=region, header=header, quiet=quiet, colClasses=cols.to.read)

    new.sample.idx <- which(colnames(gatk) == sample.id)
    colnames(gatk)[new.sample.idx+1:2] <- c('scref', 'scalt')

    # Rearrange columns so that the single cell triplet is first, then bulk triplet
    cols.to.keep <- col.strings[1:n.meta.cols]
    cols.to.keep <- c(cols.to.keep, sample.id, c('scref', 'scalt'))

    gatk <- gatk[,..cols.to.keep]

    gatk
}


# annotate `gatk.meta` with 'bulk.gt', 'bulk.dp', 'bulk.af', 'bref' and 'balt' taken from `gatk`,
# which are the bulk genotype string assigned by HaplotypeCaller, bulk depth, bulk VAF, the number
# of ref supporting bulk reads and mutation supporting bulk reads.
#
# also add the total sum of alt/ref reads across all single cells in the batch.
#
# sc.samples - list of all sample IDs supplied to SCAN2 as --sc-bam arguments
#
# legacy - SCANSNV's legacy behavior was to sum alt-supporting reads from ALL BAMs
#          except the named bulk sample to determine somatic candidate sites.
#          This can cause problems if the user supplies additional single cells
#          not for primary analysis (like large sets of low-depth cells) or
#          additional bulks that are not the primary bulk comparison (i.e., bulks
#          from other tissues).
#
# only `gatk.meta` is modified (by reference).
#' @rdname annotate_gatk
#' @export
annotate_gatk_counts <- function(gatk.meta, gatk, bulk.sample, sc.samples, legacy=FALSE, quiet=FALSE) {
    col.strings <- colnames(gatk)
    bulk.idx <- Inf
    if (!missing(bulk.sample))
        bulk.idx <- which(col.strings == bulk.sample)

    if (!quiet) {
        cat("Selecting columns:\n")
        for (i in seq_along(col.strings)) {
            if (any(i == bulk.idx + 0:2)) {
                cat(sprintf("    (%d)", i), col.strings[i], '[bulk]\n')
            }
        }
    }

    gatk.meta[, c('bulk.gt', 'bref', 'balt') :=
        list(gatk[[bulk.idx]], gatk[[bulk.idx+1]], gatk[[bulk.idx+2]])]
    gatk.meta[, c('bulk.dp', 'bulk.af') := list(bref+balt, balt/(bref+balt))]

    # One-sided binomial test that the site has 50% VAF in bulk. Alt hypothesis
    # is that VAF < 50% (i.e., a somatic mosaic).
    gatk.meta[, 'bulk.binom.prob' := pbinom(q=balt, size=bulk.dp, prob=1/2)]

    refs <- c()
    alts <- c()
    if (legacy) {
        # legacy SCANSNV behavior used every alt read count
        alts <- which(colnames(gatk) == 'alt')
        refs <- which(colnames(gatk) == 'ref')
    } else {
        #sample.col.idxs <- seq(8, ncol(gatk), 3)    # all sample column IDs
        # adding the bulk sample so that the `- bref` and `- balt` calculations below can
        # be applied whether legacy mode is chosen or not.
        sample.col.idxs <- which(colnames(gatk) %in% c(bulk.sample, sc.samples))

        refs <- sample.col.idxs + 1
        alts <- sample.col.idxs + 2
    }
    # data.table is very finicky about accessing variables in the calling scope.
    # especially bad when data.tables are nested in data.table formulae.
    tref.var <- rowSums(as.matrix(gatk[, ..refs])) - gatk.meta$bref
    talt.var <- rowSums(as.matrix(gatk[, ..alts])) - gatk.meta$balt
    just.cell.alts <- which(colnames(gatk) %in% sc.samples) + 2
    # how many cells have any supporting reads for this site
    tcells.var <- rowSums(as.matrix(gatk[, ..just.cell.alts]) > 0)

    # Annotate the total number of single cell alt and ref reads across all SC samples.
    gatk.meta[, c('tref', 'talt', 'tcells') := list(tref.var, talt.var, tcells.var)]
    gatk.meta
}


# `gatk` is a data.table, so all of these updates happen by reference.
# no need to return the result.
#
# This can be slow with add.mutsig, particularly for indels. Best used
# on chunked data.

#' Annotate a raw GATK table for the integrated table
#'
#' These functions add the site annotations of the integrated table, one
#' step each, to the site columns of a raw GATK table. They are the steps of
#' [make_integrated_table()], run in this order on each chunk of the genome:
#'
#' 1. `annotate_gatk_counts()`: bulk genotype and read counts, and the total
#'    single cell read counts.
#' 2. `annotate_gatk()`: mutation type and mutation signature channel.
#' 3. `annotate_gatk_lowmq()`: bulk alt reads at low mapping quality.
#' 4. `annotate_gatk_phasing()`: phased genotype and germline training sites.
#' 5. `annotate_gatk_panel()`: cross-sample panel counts.
#' 6. `annotate_gatk_candidate_loci()`: somatic candidate sites.
#'
#' All modify the site table `gatk.meta` (or `gatk`) by reference.
#'
#' `annotate_gatk_counts()` takes the bulk's genotype, ref and alt counts
#' from its sample columns and adds `bulk.gt`, `bref`, `balt`, `bulk.dp`,
#' `bulk.af` and `bulk.binom.prob`, the one-sided binomial probability of so
#' few bulk alt reads at 50% VAF (small for a mosaic in the bulk). It then
#' sums ref and alt reads over the single cells into `tref` and `talt`, and
#' counts cells with any alt read in `tcells`. With `legacy=TRUE`, as in
#' SCAN-SNV, every sample but the bulk counts as a single cell, which
#' misbehaves when extra cells or bulks were genotyped together.
#'
#' `annotate_gatk()` sets the table's key to `chr`, `pos`, `refnt`,
#' `altnt` (which sorts it), adds `muttype` (`"snv"` if both alleles are one
#' base, else `"indel"`) and, if `add.mutsig`, `mutsig`: the SBS96 channel
#' of SNVs ([get_3mer()]) and the ID83 channel of indels (from
#' SigProfilerMatrixGenerator). Mutation signatures need the genome's
#' BSgenome package, SigProfilerMatrixGenerator and much memory, and are
#' slow for indels.
#'
#' `annotate_gatk_lowmq()` adds `balt.lowmq`, the bulk alt read count from a
#' GATK table made with a low minimum mapping quality. Sites not in that
#' table get `NA`.
#'
#' `annotate_gatk_phasing()` adds `phased.gt` from a phasing table and
#' `training.site`: germline SNPs that train the allele balance model.
#' These are the phased hets (`0|1`, `1|0`) on diploid chromosomes and
#' phased homozygous sites (`1|1`) on haploid chromosomes, with a bulk
#' genotype. The join assumes phasing was restricted to biallelic sites.
#'
#' `annotate_gatk_panel()` joins the cross-sample panel's `nalleles`,
#' `unique.donors`, `unique.cells`, `unique.bulks`, `max.out`, `sum.out` and
#' `sum.bulk` by chromosome and position only, since sites that are
#' biallelic in one sample are often multiallelic across many. Without a
#' panel, all are 0, which cannot occur in real panel data.
#'
#' `annotate_gatk_candidate_loci()` adds `somatic.candidate`, for sites that
#' pass the filters that do not depend on a particular single cell. In
#' `"new"` mode a candidate has, for its mutation type, at most `max.bulk.alt`
#' bulk alt reads (also at low mapping quality), bulk depth at least
#' `min.bulk.dp`, `bulk.af` and `bulk.binom.prob` at most their maximums, a
#' bulk genotype of `0/0` unless the bulk filters allow bulk support, at
#' least 2 alt reads across single cells, no dbSNP ID, and no phasing
#' information (so population SNPs missing from dbSNP are excluded). In
#' `"legacy"` mode, as in the original SCAN2: at most `max.bulk.alt` bulk alt
#' reads, bulk genotype `0/0`, no dbSNP ID and at least 2 alt reads.
#'
#' @param gatk.meta The site columns of a GATK table (a
#'   [data.table::data.table]).
#' @param gatk For `annotate_gatk_counts()`, the sample columns of the same
#'   GATK table, three per sample (genotype, ref, alt). For the other
#'   functions, the site table being annotated.
#' @param bulk.sample Name of the matched bulk sample.
#' @param sc.samples Names of the single cells analyzed.
#' @param legacy If `TRUE`, count all samples but the bulk as single cells.
#' @param quiet If `FALSE`, report the columns selected or lines read.
#' @param genome.string Genome: `"hs37d5"`, `"hg38"` or `"mm10"`.
#' @param add.mutsig If `TRUE`, add the `mutsig` column.
#' @param path Path to the low mapping quality GATK table.
#' @param bulk Name of the bulk sample in that table.
#' @param region A [GenomicRanges::GRanges] with a single interval to read.
#'   `annotate_gatk_panel()` also accepts `NULL` for the whole file.
#' @param phasing.path Path to the bgzipped, tabix-indexed phasing table,
#'   with 5 columns: chromosome (named `chr`), position, ref, alt and phased
#'   genotype (`0|1`, `1|0`, `1|1` or `./.`).
#' @param haploid.chroms Names of the chromosomes that are haploid in this
#'   individual (see [haploid_chroms()]).
#' @param panel.path Path to the bgzipped, tabix-indexed cross-sample panel,
#'   or `NULL`.
#' @param snv.min.bulk.dp,indel.min.bulk.dp Minimum bulk depth.
#' @param snv.max.bulk.alt,indel.max.bulk.alt Maximum bulk alt reads.
#' @param snv.max.bulk.af,indel.max.bulk.af Maximum bulk VAF (1 disables the
#'   filter).
#' @param snv.max.bulk.binom.prob,indel.max.bulk.binom.prob Maximum
#'   `bulk.binom.prob` (1 disables the filter).
#' @param mode `"new"` or `"legacy"` candidate definition.
#' @return All are called for their side effect on the site table.
#'   `annotate_gatk_counts()`, `annotate_gatk_phasing()` and
#'   `annotate_gatk_candidate_loci()` return it; the others return it or
#'   `NULL` invisibly. `annotate_gatk_phasing()` stops if the phasing table
#'   does not have 5 columns or has other genotypes.
#' @family reading input tables
#' @keywords internal
#' @template ai-note
#' @export
#' @examples
#' if (nzchar(Sys.which("tabix"))) {
#'     f <- function(...) system.file("extdata", paste0("legacy_tiny_", ...), package="scan2")
#'     region <- GenomicRanges::GRanges("22", IRanges::IRanges(30000000, 31999999))
#'     gatk <- read_tabix_data(f("mmq60.tab.gz"), region=region,
#'         colClasses=list(character=c("chr", "refnt", "altnt"), integer="pos"))
#'     sites <- gatk[, 1:5]
#'     samples <- gatk[, -(1:5)]
#'     annotate_gatk_counts(sites, samples, bulk.sample="hunamp", sc.samples="h25", quiet=TRUE)
#'     annotate_gatk(sites, genome.string="hs37d5", add.mutsig=FALSE)
#'     annotate_gatk_lowmq(sites, path=f("mmq1.tab.gz"), bulk="hunamp", region=region, quiet=TRUE)
#'     annotate_gatk_phasing(sites, phasing.path=f("phase_info.tab.gz"), region=region,
#'         haploid.chroms=NULL, quiet=TRUE)
#'     annotate_gatk_panel(sites, panel.path=f("cross_sample_panel.tab.gz"), region=region,
#'         quiet=TRUE)
#'     annotate_gatk_candidate_loci(sites,
#'         snv.min.bulk.dp=11, snv.max.bulk.alt=0, snv.max.bulk.af=1, snv.max.bulk.binom.prob=1,
#'         indel.min.bulk.dp=11, indel.max.bulk.alt=0, indel.max.bulk.af=1,
#'         indel.max.bulk.binom.prob=1)
#'     sites[, .N, by=.(muttype, training.site, somatic.candidate)]
#' }
annotate_gatk <- function(gatk, genome.string, add.mutsig=TRUE) {
    data.table::setkey(gatk, chr, pos, refnt, altnt)

    # Determine SNV/indel status and then annotate mutation signature channels
    gatk[, muttype := ifelse(nchar(refnt) == 1 & nchar(altnt) == 1, 'snv', 'indel')]
    # allow for fast selection of SNVs or indels
    setindex(gatk, muttype)

    if (add.mutsig) {
        # This is the only place in scan2 where BSgenome is necessary.
        # This is important because BSgenome has several dependencies (in
        # particular, rtracklayer) that uses ~350 MB of RAM over the other
        # scan2 dependencies. This mem usage is multiplied when using
        # library(future), plan(multicore) for parallelization so is quite
        # significant.
        #
        # N.B. using the integrated table workflow, we should only ever
        # have to annotate these values once.
        gatk[muttype == 'snv',
            mutsig := get_3mer(chr=chr, pos=pos, refnt=refnt, altnt=altnt,
                               genome=genome_string_to_bsgenome_object(genome.string))]
        chs <- classify_indels(gatk[muttype == 'indel'], genome.string=genome.string)
        gatk[muttype == 'indel', mutsig := chs]
    }
}


# 'gatk' is a data.table to be modified by reference
#' @rdname annotate_gatk
#' @export
annotate_gatk_lowmq <- function(gatk, path, bulk, region, quiet=FALSE) {
    lowmq <- read_gatk_1sample(path, sample.id=bulk, region=region, quiet=quiet)
    data.table::setkey(lowmq, chr, pos, refnt, altnt)

    gatk[lowmq, on=.(chr,pos,refnt,altnt), balt.lowmq := i.scalt]
}


# 'gatk' is a data.table to be modified by reference
#
# 'phasing.path' points to a bgzipped, tabix indexed 5 column table with format:
#       chr, pos, refnt, altnt, phased GT string
# N.B., the first column name must be "chr"
#
# to allow the very simple table join to work well, we assume phasing was
# restricted to biallelic sites for this individual. while not ideal, the
# performance of such phasing has been good enough.
#
# To annotate phasing status (phased.hap1, phased.hap2) the estimated
# phase needs to be joined to a single cell table with alt and ref read
# counts. Based on phase, (alt,ref) maps to either (hap1,hap2) or (hap2,hap1).
#' @rdname annotate_gatk
#' @export
annotate_gatk_phasing <- function(gatk, phasing.path, region, haploid.chroms, quiet=FALSE) {
    phase.data <- read_tabix_data(path=phasing.path, region=region, quiet=quiet,
        colClasses=list(character='chr'))

    if (ncol(phase.data) != 5)
        stop('expected 5 column table')

    colnames(phase.data) <- c('chr', 'pos', 'refnt', 'altnt', 'phasedgt')

    unrecognized <- setdiff(unique(phase.data$phasedgt), c('1|1', '1|0', '0|1', './.'))
    if (length(unrecognized) > 0)
        stop(paste('phasing genotypes expected to be either 1|1, 0|1, 1|0 or ./., but found', unique(unrecognized), collapse='\n'))

    gatk <- gatk[phase.data, on=.(chr,pos,refnt,altnt), phased.gt := i.phasedgt]

    # Select the training sites. This does not exactly match legacy SCAN2, which
    # excluded training sites based on one single cell characteristic (having phased GT!=./.)
    gatk[, training.site := !is.na(phased.gt) &
        # diploid chroms: 0|1 and 1|0 hets are informative, hom 1|1 are not
        ((!(chr %in% haploid.chroms) & (!is.na(phased.gt) & phased.gt == '0|1' | phased.gt == '1|0')) |
        # haploid chroms: 0|1 and 1|0 hets are artifacts and hom 1|1 is informative
            (chr %in% haploid.chroms & !is.na(phased.gt) & phased.gt == '1|1')) & bulk.gt != './.']

    gatk
}


# if 'panel.path' is NULL, then columns with dummy counts of 0 (so as to
# not throw off filters) will be joined. this is easily discernable from
# real data since unique.donors can never be <1 for any non-ref site in
# this sample (the donor would include this one).
#' @rdname annotate_gatk
#' @export
annotate_gatk_panel <- function(gatk, panel.path, region=NULL, quiet=FALSE) {
    if (!is.null(panel.path)) {
        panel <- read_tabix_data(path=panel.path, region=region, quiet=quiet,
            colClasses=list(character='chr'))  # force chromosome to be interpreted as a string

        # update by reference
        # N.B. only join by chromosome and position here. Because the panel often
        # involves 50+ cells and 10+ individuals, it is common for sites that
        # would be biallelic in this sample to become multiallelic when considering
        # all samples.
        # At multiallelic sites, the panel counts actually do not tell us which of
        # the alleles is supported in the other cells/subjects, only that there are
        # non-reference alleles supported in those other cells/subjects. One day
        # we will hopefully avoid this by decomposing alleles via vcfallelicprimitives
        # or some similar tool.
        gatk[panel, on=.(chr,pos),
            c('nalleles', 'unique.donors', 'unique.cells', 'unique.bulks', 'max.out', 'sum.out', 'sum.bulk') :=
                list(i.nalleles, i.unique.donors, i.unique.cells, i.unique.bulks, i.max.out, i.sum.out, i.sum.bulk)]
    } else {
        gatk[,
            c('nalleles', 'unique.donors', 'unique.cells', 'unique.bulks', 'max.out', 'sum.out', 'sum.bulk') :=
                list(0, 0, 0, 0, 0, 0, 0)]
    }
}


# Adds a columns `somatic.candidate` to `gatk` by reference. Loci with
# somatic.candidate=TRUE pass some of the basic requirements to be considered
# a mutation locus, meaning the site may be a candidate in at least one single
# cell.
#
# if max.bulk.af or max.bulk.binom.prob are 1, then the filter would not remove
# any sites (except perhaps NA/NaNs).  When that is the case, do not change
# behavior w.r.t. requiring bulk.gt=0/0.
#
# Any filter not dependent on specific single cell info (e.g., min.bulk.dp)
# should be applied here.
#' @rdname annotate_gatk
#' @export
annotate_gatk_candidate_loci <- function(gatk, snv.min.bulk.dp, snv.max.bulk.alt, snv.max.bulk.af, snv.max.bulk.binom.prob, indel.min.bulk.dp, indel.max.bulk.alt, indel.max.bulk.af, indel.max.bulk.binom.prob, mode=c('new', 'legacy'))
{
    mode <- match.arg(mode)

    # In legacy mode, bulk depth and bulk alt reads in the low MMQ GATK table
    # were checked later in the pipeline. However, since these do not change
    # from single cell to single cell, we prefer to handle them here.
    # bulk.af was never checked because max bulk alt was always 0 in legacy.
    if (mode == 'new') {
        snv.allow.bulk.gt <- snv.max.bulk.alt > 0 | (snv.max.bulk.af < 1 & snv.max.bulk.af > 0) | (snv.max.bulk.binom.prob < 1 & snv.max.bulk.binom.prob > 0)
        indel.allow.bulk.gt <- indel.max.bulk.alt > 0 | (indel.max.bulk.af < 1 & indel.max.bulk.af > 0) | (indel.max.bulk.binom.prob < 1 & indel.max.bulk.binom.prob > 0)

        gatk[, somatic.candidate :=
            ((muttype == 'snv' & balt <= snv.max.bulk.alt & 
                bulk.dp >= snv.min.bulk.dp &
                !is.na(bulk.af) & bulk.af <= snv.max.bulk.af &
                !is.na(bulk.binom.prob) & bulk.binom.prob <= snv.max.bulk.binom.prob &
                (is.na(balt.lowmq) | balt.lowmq <= snv.max.bulk.alt) &
                # to continue old SCAN2 (intended for non-clonal calling) behavior, require
                # bulk.gt==0/0 when the user doesn't allow any bulk read support.
                (snv.allow.bulk.gt | bulk.gt == '0/0')
            ) |
            (muttype == 'indel' & balt <= indel.max.bulk.alt &
                bulk.dp >= indel.min.bulk.dp &
                !is.na(bulk.af) & bulk.af <= indel.max.bulk.af &
                !is.na(bulk.binom.prob) & bulk.binom.prob <= indel.max.bulk.binom.prob &
                (is.na(balt.lowmq) | balt.lowmq <= indel.max.bulk.alt) &
                (indel.allow.bulk.gt | bulk.gt == '0/0')
            )) &
            # N.B. talt >= 2 becomes a less useful cutoff as #cells increases..
            # 07/2025: turns out there are entries in 1000 genomes phasing panel with
            # high population AFs that are somehow not in dbsnp. When relaxing the
            # bulk filters, must ensure no training sites become somatic candidates
            # (or sites that were phased but weren't good enough to become training data)
            # are admitted as somatic candidates.
            talt >= 2 & dbsnp == '.' & training.site == FALSE & (is.na(phased.gt) | phased.gt == '')]
    } else if (mode == 'legacy') {
        gatk[, somatic.candidate :=
            ((muttype == 'snv' & balt <= snv.max.bulk.alt) |
             (muttype == 'indel' & balt <= indel.max.bulk.alt)) &
            bulk.gt == '0/0' & dbsnp == '.' & talt >= 2]
    } else
        stop('unrecognized mode')

    gatk
}


# Again, modifying 'gatk' by reference.
# Returns list of resampling auxiliary data with one entry for SNVs and one for indels
# and modifies `gatk` by reference.
# FIXME: germline indels, not germline SNVs, were used by legacy SCAN2 calling when
# downsampling. This is right and wrong in various scenarios:
#    - For sensitivity estimation, this is WRONG because only hSNPs are used to
#      in AB model inference. Thus, to best reflect sensitivity due to proximity
#      to AB model training sites (somatic sites closer to training sites have more
#      accurate AB estimates and therefore probably higher sensitivity), only hSNPs
#      should be used.
#    - For CIGAR op filtering, this is CORRECT because somatic indel CIGAR profiles
#      should be compared to germline indel CIGAR profiles. Of course, applying certain
#      CIGAR op filters (indel ops) is actually incorrect either way.
# In any case, this likely has a relatively insignificant effect so we are leaving it as
# it was in legacy calling for now.

#' Choose the resampled germline training sites
#'
#' Selects, for SNVs and indels separately, a subset of germline training
#' sites whose distances to the nearest other training site match the
#' distances of somatic candidates to their nearest training site (see
#' [resample_germline()]), and marks them in a `resampled.training.site`
#' column. The SCAN2 pipeline runs this once on the whole integrated table
#' (in [make_integrated_table()]) so that every cell uses the same set.
#' Resampled sites are used to estimate sensitivity and as the null sites of
#' the CIGAR filters.
#'
#' Training sites close to other training sites get better allele balance
#' estimates than typical somatic candidates, so using all of them would
#' overestimate sensitivity. As in legacy SCAN2, indels are resampled
#' against germline indel training sites, although the allele balance model
#' is fit only to SNPs; the effect is likely small.
#'
#' @param gatk The integrated table: a [data.table::data.table] with all
#'   site columns of the integrated table except `resampled.training.site`,
#'   then the sample columns. Modified by reference.
#' @param M Rejection sampling constant; larger values keep fewer sites. See
#'   [resample_germline()].
#' @param seed Random seed, for reproducible selection.
#' @return A list with elements `snv` and `indel`, each the result of
#'   [resample_germline()]. `gatk` gains the logical column
#'   `resampled.training.site` (`FALSE` for non-training sites), moved to
#'   the end of the site columns.
#' @family reading input tables
#' @keywords internal
#' @template ai-note
#' @export
#' @examples
#' if (nzchar(Sys.which("tabix"))) {
#'     path <- system.file("extdata", "legacy_tiny_integrated_table.tab.gz", package="scan2")
#'     inttab <- read_tabix_data(path)
#'     inttab[, resampled.training.site := NULL]   # choose them again
#'     details <- gatk_resample_training_sites(inttab, M=20, seed=0)
#'     print(inttab[training.site == TRUE, table(muttype, resampled.training.site)])
#'     head(details$snv$selection)
#' }
gatk_resample_training_sites <- function(gatk, M=20, seed=0) {
    ret <- list()

    for (mt in c('snv', 'indel')) {
        aux.data <- resample_germline(
            sites=gatk[somatic.candidate == TRUE & muttype == mt],
            hsnps=gatk[training.site == TRUE & muttype == mt],
            M=M, seed=seed)

        # aux.data$selection is aligned to the 'hsnps' table above in resample_germline()
        gatk[training.site == TRUE & muttype == mt,
            resampled.training.site := aux.data$selection$keep]
        ret[[mt]] <- aux.data
    }

    gatk[is.na(resampled.training.site), resampled.training.site := FALSE]

    # reorder columns so that resampled.training.site, applicable to all single
    # cells in the integrated table, is in the left block of columns. the right block of
    # columns is intended to only contain per-sample read count data.
    #
    # must use column numbers because column names are not unique: each sample has a 'ref'
    # and 'alt' column.
    n.meta.cols <- length(integrated.table.meta.cols)
    data.table::setcolorder(gatk, neworder=c(1:(n.meta.cols-1), ncol(gatk), n.meta.cols:(ncol(gatk)-1)))

    return(ret)
}


# Write, bgzip and tabix index the integrated table
# 'out.tab' is TEMPORARY. The final file is out.tab.gz.

#' Write the integrated table
#'
#' Writes the integrated table made by [make_integrated_table()] as a
#' tab-separated file, compresses it with bgzip and indexes it with tabix,
#' so that it can be read by region.
#'
#' The header line starts with `#` so that tabix skips it. The uncompressed
#' file `out.tab` is left in place.
#'
#' @param inttab The integrated table, a [data.table::data.table] whose
#'   first two columns are chromosome and position.
#' @param out.tab Path for the uncompressed table.
#' @param out.tab.gz Path for the compressed table. Note that the default is
#'   the fixed name `"out.tab.gz"` in the working directory, not `out.tab`
#'   with `.gz` added.
#' @param overwrite If `FALSE`, stop if either output file exists.
#' @return The path of the tabix index (`out.tab.gz` with `.tbi` added), as
#'   returned by [Rsamtools::indexTabix()].
#' @family file writing
#' @keywords internal
#' @template ai-note
#' @export
#' @examples
#' if (nzchar(Sys.which("tabix"))) {
#'     path <- system.file("extdata", "legacy_tiny_integrated_table.tab.gz", package="scan2")
#'     inttab <- read_tabix_data(path)
#'     out <- tempfile(fileext=".tab")
#'     write_integrated_table(inttab, out.tab=out, out.tab.gz=paste0(out, ".gz"))
#' }
write_integrated_table <- function(inttab, out.tab,
    out.tab.gz=paste0('out.tab', '.gz'), overwrite=FALSE)
{
    if (file.exists(out.tab) && !overwrite)
        stop(paste('output file', out.tab, 'already exists, please delete it first'))

    if (file.exists(out.tab.gz) && !overwrite)
        stop(paste('output file', out.tab.gz, 'already exists, please delete it first'))

    colnames(inttab)[1] <- paste0('#', colnames(inttab)[1]) # hack to comment out the header
    data.table::fwrite(inttab, file=out.tab, sep='\t', na='NA', quote=FALSE)
    Rsamtools::bgzip(out.tab, out.tab.gz, overwrite=overwrite)
    # if we get here, overwrite is either TRUE or the file didn't exist,
    # so there's no danger of deleting a file without warning.
    #unlink(out.tab)
    Rsamtools::indexTabix(file=out.tab.gz, format='vcf', comment='#')
}
