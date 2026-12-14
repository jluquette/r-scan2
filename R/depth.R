# Some extra work to make sure we only read in the part of the
# table relevant to one sample. Otherwise, memory can become
# an issue for projects with 10s-100s of cells.
#
# region can be a GRanges object with a single interval to read only
# a subset of the GATK table. The table is tabix indexed, so this can
# be done quickly.
#
# keep.coords - whether to keep the chrom/pos columns. these files are
#    basepair resolution, so doubling the memory required for reading
#    can have a large impact on RAM needed.

#' Read depths of one single cell and its bulk from a joint depth matrix
#'
#' The SCAN2 pipeline records the sequencing depth of every sample at every
#' base in one tabix-indexed table, the joint depth matrix. These functions
#' read the two columns for one single cell and its matched bulk.
#' `read_depth_2sample()` returns the depths themselves;
#' `digest_depth_2sample()` counts bases by (single cell depth, bulk depth),
#' which is how the pipeline profiles depth for sensitivity and burden
#' estimates (see [digest_depth_profile()]); `compute_callable_region()`
#' returns the regions where both depths pass minimums, used by
#' [make_callable_regions()].
#'
#' The matrix must be bgzipped and tabix-indexed with a header line whose
#' first two columns are the chromosome and position, followed by one depth
#' column per sample, named by sample. Only the needed columns are read,
#' which matters for projects with tens to hundreds of cells. Reading a
#' `region` needs the `tabix` command line tool; without a region the whole
#' file is read with `gunzip`.
#'
#' `digest_depth_2sample()` caps both depths at `clamp.dp`, so the last row
#' and column count all bases at that depth or more. The table always has
#' `clamp.dp + 1` rows and columns, even if few depths occur.
#'
#' @param path Path to the bgzipped, tabix-indexed joint depth matrix.
#' @param sc.sample,bulk.sample Column names of the single cell and the
#'   bulk.
#' @param keep.coords If `TRUE`, also return the chromosome and position
#'   columns. Dropping them halves the memory used.
#' @param region A [GenomicRanges::GRanges] with a single interval to read,
#'   or `NULL` to read the whole file.
#' @param quiet If `FALSE`, print which columns are read.
#' @param clamp.dp Maximum depth recorded; higher depths are counted as
#'   `clamp.dp`.
#' @param min.sc.dp,min.bulk.dp Minimum single cell and bulk depth for a
#'   base to be callable.
#' @return `read_depth_2sample()`: a [data.table::data.table] with columns
#'   `chr` and `pos` (if `keep.coords`), then the single cell and bulk depths
#'   (integer), named after the samples.
#'
#'   `digest_depth_2sample()`: a `table` of `clamp.dp + 1` by `clamp.dp + 1`
#'   base counts; rows are single cell depths and columns bulk depths, from
#'   0 to `clamp.dp`. All zeros if no bases are read.
#'
#'   `compute_callable_region()`: a [GenomicRanges::GRanges] of the bases with
#'   single cell depth at least `min.sc.dp` and bulk depth at least
#'   `min.bulk.dp`, with adjacent bases merged.
#'
#'   Each stops with an error if a sample is not a column of the matrix.
#' @family depth and callable regions
#' @keywords internal
#' @template ai-note
#' @export
#' @examples
#' if (nzchar(Sys.which("tabix"))) {
#'     # A tiny joint depth matrix for 10 bases of chromosome 22
#'     tab <- tempfile(fileext=".tab")
#'     writeLines(c("#chr\tpos\th25\thunamp",
#'         paste("22", 1001:1010, c(0, 3, 8, 12, 15, 9, 4, 0, 20, 30),
#'             c(25, 28, 30, 31, 29, 30, 27, 26, 33, 35), sep="\t")), tab)
#'     gz <- Rsamtools::bgzip(tab)
#'     Rsamtools::indexTabix(gz, seq=1, start=2, end=2, comment="#")
#'
#'     print(read_depth_2sample(gz, sc.sample="h25", bulk.sample="hunamp"))
#'     region <- GenomicRanges::GRanges("22", IRanges::IRanges(1003, 1006))
#'     print(read_depth_2sample(gz, "h25", "hunamp", region=region, keep.coords=FALSE,
#'         quiet=TRUE))
#'
#'     dptab <- digest_depth_2sample(gz, "h25", "hunamp", clamp.dp=40, quiet=TRUE)
#'     print(dim(dptab))
#'     print(dptab["12", "31"])   # bases with single cell depth 12 and bulk depth 31
#'
#'     compute_callable_region(gz, "h25", "hunamp", min.sc.dp=6, min.bulk.dp=11, quiet=TRUE)
#' }
read_depth_2sample <- function(path, sc.sample, bulk.sample, keep.coords=TRUE, region=NULL, quiet=FALSE) {
    tf <- Rsamtools::TabixFile(path)
    open(tf)
    header <- read_tabix_header(tf)
    close(tf)
    col.strings <- strsplit(header, '\t')[[1]]

    if (!(sc.sample %in% col.strings))
        stop(paste('single cell sample', sc.sample, 'not found in table'))
    sc.sample.idx <- which(col.strings == sc.sample)

    if (!(bulk.sample %in% col.strings))
        stop(paste('bulk sample', bulk.sample, 'not found in table'))
    bulk.sample.idx <- which(col.strings == bulk.sample)

    if (!quiet) {
        cat("Selecting columns:\n")
        for (i in seq_along(col.strings)) {
            if (i == sc.sample.idx) {
                cat(sprintf("    (%d)", i), col.strings[i], '[single cell]\n')
            } else if (i == bulk.sample.idx) {
                cat(sprintf("    (%d)", i), col.strings[i], '[bulk]\n')
            } else {
                cat(sprintf("    (%d)\n", i))
            }
        }
    }
    
    cols.to.read <- rep("NULL", length(col.strings))
    cols.to.read[c(sc.sample.idx, bulk.sample.idx)] <- c('integer', 'integer')

    # Do we need chromosome/position?
    if (keep.coords)
        cols.to.read[1:2] <- c('character', 'integer')

    # Reading in a somewhat preparsed GATK DepthOfCoverage table
    gatk.doc <- read_tabix_data(path=path, region=region, header=header, quiet=quiet, colClasses=cols.to.read)

    colorder <- c(sc.sample, bulk.sample)
    if (keep.coords)
        colorder <- c('chr', 'pos', colorder)
    setcolorder(gatk.doc, colorder)

    gatk.doc
}


# Some extra work to make sure we only read in the part of the
# table relevant to one sample. Otherwise, memory can become
# an issue for projects with 10s-100s of cells.
#
# region can be a GRanges object with a single interval to read only
# a subset of the GATK table. The table is tabix indexed, so this can
# be done quickly.
#' @rdname read_depth_2sample
#' @export
digest_depth_2sample <- function(path, sc.sample, bulk.sample, clamp.dp=500, region=NULL, quiet=FALSE) {
    gatk.doc <- read_depth_2sample(path=path,
        sc.sample=sc.sample, bulk.sample=bulk.sample,
        keep.coords=FALSE, region=region, quiet=quiet)

    if (nrow(gatk.doc) > 0) {
        # Set maximum depth to clamp.dp
        gatk.doc <- gatk.doc[, lapply(.SD, pmin, clamp.dp)]

        # add points (0,0) ... (clamp.dp,clamp.dp) to the gatk depthofcoverage output
        # so that the result of R's table() will at least be (clamp.dp x clamp.dp)
        # in dimension.
        # subtracting one from the diagonal easily removes this afterward.
        gatk.doc <- rbind(gatk.doc, data.table(0:clamp.dp, 0:clamp.dp), use.names=FALSE)
    } else {
        gatk.doc <- data.table(0:clamp.dp, 0:clamp.dp)
    }

    dptab <- table(gatk.doc) - diag(clamp.dp+1)
    dptab
}


# Returns a GRanges object of all ranges passing the minimum depth cutoffs
# given in min.sc.dp and min.bulk.dp.
#' @rdname read_depth_2sample
#' @export
compute_callable_region <- function(path, sc.sample, bulk.sample, min.sc.dp, min.bulk.dp, region=NULL, quiet=FALSE)
{
    gatk.doc <- read_depth_2sample(path=path,
        sc.sample=sc.sample, bulk.sample=bulk.sample,
        keep.coords=TRUE, region=region, quiet=quiet)

    colnames(gatk.doc)[3:4] <- c('sc.dp', 'bulk.dp')
    gatk.doc <- gatk.doc[sc.dp >= min.sc.dp & bulk.dp >= min.bulk.dp]
    # GPos() doesn't support reduce() so sadly it seems we don't have the
    # option to use it for more memory efficiency.
    g <- reduce(GRanges(seqnames=gatk.doc$chr, ranges=IRanges(start=gatk.doc$pos, end=gatk.doc$pos)))
    g
}



#' Mean sequencing depth of a single cell and its bulk
#'
#' Returns the average depth of the single cell and the matched bulk over the
#' analyzed bases, computed from the joint depth table made by
#' [digest_depth_profile()]. `helper_mean_coverage()` does the same for any
#' depth table.
#'
#' Depths above the table's clamp (500 by default) count as the clamp
#' value, so very deep samples are slightly underestimated. Bases at depth 0
#' are included in the average.
#'
#' Methods:
#' * `SCAN2`: needs the `depth.profile` slot.
#' * `summary.SCAN2`: uses the depth table stored in the summary.
#' * `list` of either: one row per object, named by single cell.
#'
#' @param x A [SCAN2][SCAN2-class] or [summary.SCAN2][summary.SCAN2-class]
#'   object, or a list of them. Not used by `helper_mean_coverage()`.
#' @param include.sex.chroms If `TRUE`, include the sex chromosomes; by
#'   default only autosomes are used.
#' @param dptab A depth table: base counts with single cell depths as rows
#'   and bulk depths as columns, whose row and column names are the depths.
#' @return A named numeric vector with elements `single.cell` and `bulk`.
#'   For a list, a matrix with one row per object.
#' @family scan2 object data access
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' mean_coverage(x)
#' s <- example_scan2(summary=TRUE)
#' mean_coverage(s)
#' mean_coverage(list(s, s))
#'
#' # From a 3 x 3 depth table: 10 bases at depth 0 in both samples, ...
#' tab <- matrix(c(10, 5, 0, 20, 1, 1, 0, 2, 3), nrow=3, dimnames=list(0:2, 0:2))
#' helper_mean_coverage(NULL, tab)
setGeneric("mean_coverage", function(x, include.sex.chroms=FALSE) standardGeneric("mean_coverage"))
#' @rdname mean_coverage
setMethod("mean_coverage", "SCAN2", function(x, include.sex.chroms=FALSE) {
    check_slots(x, 'depth.profile')
    helper_mean_coverage(x, dptab(x, include.sex.chroms=include.sex.chroms))
})

#' @rdname mean_coverage
setMethod("mean_coverage", "summary.SCAN2", function(x, include.sex.chroms=FALSE) {
    helper_mean_coverage(x, dptab(x, include.sex.chroms=include.sex.chroms))
})

#' @rdname mean_coverage
setMethod("mean_coverage", "list", function(x, include.sex.chroms=FALSE) {
    check_scan2_list(x)
    do.call(rbind, lapply(setNames(x, name(x)), mean_coverage))
})

#' @rdname mean_coverage
#' @export
helper_mean_coverage <- function(x, dptab) {
    # rows correspond to single cell depth values, starting at 0 (row 1 = #bases at dp=0,
    # row 2 = #bases at dp=1, ...). rownames() actually records dp values as strings.
    # columns correspond to bulk in the same way
    c(single.cell=sum(rowSums(dptab) * as.numeric(rownames(dptab))) / sum(dptab),
      bulk=sum(colSums(dptab) * as.numeric(colnames(dptab))) / sum(dptab))
}
