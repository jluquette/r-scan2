#' @rdname write_vcf
#' @param ref.genome Path to the reference FASTA. Its index
#'   (`<ref.genome>.fai`) must exist; it lists the contigs.
#' @export
helper_vcf_header <- function(object, ref.genome) {
    # read the FASTA index for the reference
    fai <- read.table(paste0(ref.genome, '.fai'), sep='\t', stringsAsFactors=FALSE)

    #filter.descs <- compute_filter_reasons(object@gatk,
        #target.fdr=target.fdr,
        #return.filter.descriptions=TRUE)
    filter.descs <- compute_filter_reasons(return.filter.descriptions=TRUE)
    vcf.header <- c(
        '##fileformat=VCFv4.4',
        paste0('##fileDate=', Sys.Date()),
        '##source=r-scan2',
        paste0('##r-scan2_version_for_analysis=', object@package.version),
        paste0('##r-scan2_version_for_vcf=', get_rscan2_version()),
        sprintf('##FILTER=<ID=%s,Description="%s">', names(filter.descs), filter.descs),
        '##INFO=<ID=DB,Number=0,Type=Flag,Description="dbSNP common variant.">',
        '##INFO=<ID=MSC,Number=A,Type=String,Description="Mutation signature channel assigned to each allele at this locus">',
        '##INFO=<ID=BALT_LOWMQ,Number=1,Type=Integer,Description="Number of mutation supporting reads in bulk using a low mapping quality cutoff (=1)">',
        '##INFO=<ID=TS,Number=0,Type=Flag,Description="Germline heterozygoius variant marked as a training site. N.B. only SNV training sites are used for AB model parameter fitting and AB estimation. Indel training sites are used primarily for sensitivity estimation.">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype string.">',
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele-specific depth.">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Total depth.">',
        '##FORMAT=<ID=AF,Number=A,Type=Float,Description="Fraction of reads supporting the variant allele.">',
        '##FORMAT=<ID=AB,Number=1,Type=Float,Description="Estimated allele balance at this locus. Not applicable to bulk.">',
        '##FORMAT=<ID=ABSD,Number=1,Type=Float,Description="Uncertainty in the allele balance estimate at this locus. Corresponds to the standard deviation of the Gaussian process. After transforming the allele balance (AB) measurement from [0,1] to the gp.mu=[-inf,inf] space, the allele balance distribution at this site is Normal(gp.mu(AB), ABSD). Not applicable to bulk.">',
        '##FORMAT=<ID=ABC,Number=A,Type=Float,Description="Allele balance consistency test between this mutation\'s AF and the model-estimated AB. Not applicable to bulk.">',
        '##FORMAT=<ID=PAA,Number=1,Type=Float,Description="Pre-amplification artifact score, -log10 scale. Not applicable to bulk.">',
        '##FORMAT=<ID=AA,Number=1,Type=Float,Description="Amplification artifact score, -log10 scale. Not applicable to bulk.">',
        '##FORMAT=<ID=GQ,Number=1,Type=Float,Description="Genotype quality estimated by the worse of the two artifact tests: min(PAA, AA). Not applicable to bulk.">',
        '##FORMAT=<ID=SC,Number=A,Type=Integer,Description="Allele is a somatic mutation candiate in this cell.">',
        '##META=<ID=SampleType,Type=String,Number=.,Values=[SingleCell,Bulk,Extra]>',
        sprintf('##SAMPLE=<ID=%s,SampleType=SingleCell,Description="%s">', object@single.cell, "Single cell"),
        sprintf('##SAMPLE=<ID=%s,SampleType=Bulk,Description="%s">', object@bulk, "Matched bulk"),
        sprintf('##PEDIGREE=<ID=%s,Original=%s>', object@single.cell, object@bulk),
        sprintf('##reference=%s', ref.genome),
        sprintf('##contig=<ID=%s,length=%d>', fai[,1], fai[,2]),
        paste(c("#CHROM", "POS", 'ID', 'REF', 'ALT', 'QUAL', 'FILTER',
            'INFO', 'FORMAT', object@single.cell, object@bulk), collapse='\t')
    )
    vcf.header
}

#' @rdname write_vcf
#' @param gatk A site table (the same form as `gatktab`).
#' @export
helper_build_info_string <- function(gatk) {
    info <- sprintf("MSC=%s;BALT_LOWMQ=%s",
        ifelse(is.na(gatk$mutsig), '.', gatk$mutsig),
        ifelse(is.na(gatk$balt.lowmq), '.', as.character(gatk$balt.lowmq)))
    info <- paste0(info, ifelse(gatk$dbsnp == '.', '', ';DB'))
    info <- paste0(info, ifelse(gatk$training.site, ';TS', ''))
    info
}


# Write out a results data frame to out.file
# set file to NULL to return the VCF data in a data.table rather
# than writing to file.
#' Write SCAN2 results as a VCF file
#'
#' Writes the sites of a SCAN2 analysis to a VCF (version 4.4) with one
#' column for the single cell and one for the matched bulk. Use it to share
#' calls or to load them into other variant tools.
#'
#' Every row of `gatktab` is written, not only the calls: by default all
#' sites in [data()], sorted in the reference's contig order. Calls (VAF
#' based or signature rescued) get genotype `0/1` in the single cell, all
#' other sites `./.`. The FILTER column is `PASS`, `RESCUE` or the list of
#' failed filters from [compute_filter_reasons()], at the target FDR used
#' for the calls (from `call.mutations` for a [SCAN2][SCAN2-class] object,
#' from the stored summary for a [summary.SCAN2][summary.SCAN2-class]
#' object). With `simple.filters=TRUE` the hard filters are reported as one
#' `hard.filters` reason. The ID column holds the dbSNP ID and QUAL is `.`.
#'
#' INFO fields: `MSC` (mutation signature channel), `BALT_LOWMQ` (bulk alt
#' reads at low mapping quality), `DB` (dbSNP site) and `TS` (germline
#' training site). FORMAT fields for the single cell: `GT`, `DP`, `AD`,
#' `AF`, `AB` and `ABSD` (allele balance estimate and its standard
#' deviation), `ABC` (allele balance consistency, -log10 p-value), `PAA` and
#' `AA` (pre-amplification and amplification artifact scores, -log10 FDR),
#' `GQ` (the smaller of `PAA` and `AA`) and `SC` (1 if a somatic candidate).
#' For the bulk, `GT` (phased when known), `DP`, `AD` and `AF`; the
#' remaining fields are `.`. The header documents every field and filter.
#'
#' The header needs the reference FASTA index (`<config$ref>.fai`) and the
#' contig order needs the genome's BSgenome package (see
#' [genome_string_to_bsgenome_object()]). With `file=NULL` nothing is
#' written and the header is not built, so no FASTA is needed.
#'
#' `helper_write_vcf()` writes a site table with a given header.
#' `helper_vcf_header()` builds the header lines and
#' `helper_build_info_string()` the INFO column.
#'
#' @param object A [SCAN2][SCAN2-class] or
#'   [summary.SCAN2][summary.SCAN2-class] object with mutations called.
#' @param file Output path. `NULL` returns the VCF rows as a data.table
#'   instead; `"/dev/stdout"` writes to standard output.
#' @param gatktab Site table to write; by default `data(object)`.
#' @param simple.filters If `TRUE`, report the hard filters as one
#'   `hard.filters` reason in the FILTER column.
#' @param overwrite If `FALSE`, stop when `file` already exists.
#' @param config Analysis configuration; only `config$ref`, the reference
#'   FASTA path, is used. Defaults to the object's configuration.
#' @return With `file=NULL`, a data.table with one row per site and
#'   columns `chr`, `pos`, `dbsnp`, `refnt`, `altnt`, `qual`, `filter`,
#'   `info`, `format`, `sc` and `bulk`. Otherwise called to write the file;
#'   the return value is not meaningful. `helper_vcf_header()` returns a
#'   character vector of header lines, ending with the `#CHROM` line.
#'   `helper_build_info_string()` returns a character vector, one INFO
#'   string per row.
#' @family file writing
#' @template ai-note
#' @export
#' @examples
#' s <- example_scan2(summary=TRUE)
#' helper_build_info_string(data(s)[1:3])
#' if (requireNamespace("BSgenome.Hsapiens.1000genomes.hs37d5", quietly=TRUE)) {
#'     v <- write_vcf(s, file=NULL)
#'     v[1:3, .(chr, pos, filter, info)]
#' }
#' \dontrun{
#' # Writing a file needs the reference FASTA and its .fai index
#' x <- example_scan2()
#' write_vcf(x, file="h25.vcf", config=list(ref="/path/to/hs37d5.fa"))
#' }
setGeneric("write_vcf", function(object, file, gatktab=data(object), simple.filters=FALSE, overwrite=FALSE, config=object@config)
    standardGeneric("write_vcf"))
#' @rdname write_vcf
setMethod("write_vcf", "SCAN2", function(object, file, gatktab=data(object), simple.filters=FALSE, overwrite=FALSE, config=object@config)
{
    helper_write_vcf(gatktab=gatktab, file=file,
        header=helper_vcf_header(object, ref.genome=config$ref),
        # use call.mutations$target.fdr rather than config$target_fdr since config$target_fdr
        # does not update on calls to, e.g., call.mutations(target.fdr)
        target.fdr=object@call.mutations$target.fdr,
        genome.string=object@genome.string,
        simple.filters=simple.filters, overwrite=overwrite)
})

# Currently, the only difference is where target.fdr is taken from
#' @rdname write_vcf
setMethod("write_vcf", "summary.SCAN2", function(object, file, gatktab=data(object), simple.filters=FALSE, overwrite=FALSE, config=object@config)
{
    helper_write_vcf(gatktab=gatktab, file=file,
        header=helper_vcf_header(object, ref.genome=config$ref),
        target.fdr=object@call.mutations.and.mutburden$selected.target.fdr,
        genome.string=object@genome.string,
        simple.filters=simple.filters, overwrite=overwrite)
})

#' @rdname write_vcf
#' @param header Header lines to write first, such as from
#'   `helper_vcf_header()`. Not used when `file=NULL`.
#' @param target.fdr Target FDR for the FILTER column.
#' @param genome.string Genome, e.g. `"hs37d5"`; sets the contig order.
#' @export
helper_write_vcf <- function(gatktab, file, header, target.fdr, genome.string, simple.filters=FALSE, overwrite=FALSE) {
    write.file <- !is.null(file)

    # convenience for writing to stdout
    if (write.file && file == '/dev/stdout')
        overwrite <- TRUE

    if (write.file && !overwrite) {
        if (file.exists(file)) {
            stop(sprintf("output file %s already exists, please delete it first", file))
        }
    }
    if (write.file) {
        f <- file(file, 'w', raw=file == '/dev/stdout')
        on.exit(close(f))
        writeLines(header, con=f)
    }

    rescue.col <- rep(FALSE, nrow(gatktab))
    if ('rescue' %in% colnames(gatktab))
        rescue.col <- gatktab$rescue

    contigs <- seqnames(genome_string_to_bsgenome_object(genome.string))
    s <- gatktab[,.(
        # factorize chromosome so that it can be sorted to match contig list
        chr=factor(chr, levels=contigs, ordered=TRUE),
        pos, dbsnp, refnt, altnt, qual='.',
        filter=compute_filter_reasons(gatktab, target.fdr=target.fdr, simple.filters=simple.filters),
        info=helper_build_info_string(gatktab),
        format='GT:DP:AD:AF:AB:ABSD:ABC:PAA:AA:GQ:SC',
        sc=sprintf("%s:%d:%d,%d:%s:%s:%s:%s:%s:%s:%s:%d",
            ifelse((!is.na(pass) & pass) | (!is.na(rescue.col) & rescue.col), '0/1', './.'),
            dp, scref, scalt,
            ifelse(is.na(af), '.', sprintf("%0.4f", af)),
            ifelse(is.na(ab), '.', sprintf("%0.4f", ab)),
            ifelse(is.na(gp.sd), '.', sprintf("%0.4f", gp.sd)),
            ifelse(is.na(abc.pv), '.', sprintf('%0.4f', -log10(abc.pv))),
            ifelse(is.na(lysis.fdr), '.', sprintf('%0.4f', -log10(lysis.fdr))),
            ifelse(is.na(mda.fdr), '.', sprintf('%0.4f', -log10(mda.fdr))),
            ifelse(is.na(mda.fdr) | is.na(lysis.fdr), '.',
                sprintf('%0.4f', pmin(-log10(lysis.fdr),-log10(mda.fdr)))),
            1*somatic.candidate),
        bulk=sprintf("%s:%d:%d,%d:%s:.:.:.:.:.:.",
            ifelse(is.na(phased.gt), bulk.gt, phased.gt),
            bulk.dp, bref, balt,
            ifelse(is.na(bulk.af), '.', sprintf('%0.4f', bulk.af)))
    )][order(chr,pos)]

    if (!write.file)
        return(s)
 
    if (nrow(s) > 0) {
        writeLines(s[,paste(chr,pos,dbsnp,refnt,altnt,qual,filter,info,format,sc,bulk,sep='\t')], con=f)
    }
}
