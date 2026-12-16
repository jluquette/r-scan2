#' @rdname read_tabix_data
#' @export
read_tabix_header <- function(tf) {
     sub('^#', '', tail(Rsamtools::headerTabix(tf)$header, 1))
}


#' @rdname read_tabix_data
#' @export
tabix_read_only_cols <- function(path, header, colClasses, region=NULL) {
    # Rsamtools::scanTabix does not provide a mechanism to read a subset of
    # columns. This causes major memory over-usage in large projects with
    # 10s-100s of cells when reading joint/integrated tables.
    if (!is.null(region) && length(region) > 1)
        stop('region must contain only a single interval')

    # As far as I know, there is no way or the tabix command to return
    # the entire file. So when region is null, we can't use the same
    # tabix system call method. This is unfortunate since it'd be nice to
    # not have special behavior when region=NULL, but I suppose it can't
    # be avoided.
    # grep -v drops the header, whose lines start with '#'
    if (is.null(region)) {
        command <- paste('gunzip -c', shQuote(path), "| grep -v '^#'")
    } else {
        command <- paste('tabix', shQuote(path))
        if (!is.null(region))
            command <- paste(command,
                sprintf('%s:%d-%d', seqnames(region)[1], start(region)[1], end(region)[1]))
    }

    # handle two types of colClasses:
    #  1. character vector of types, 1 per column. If any column is not specified
    #     then it is not read.
    #  2. list of column types with names in the form of, e.g., character=c('column 1', 'column 7', ...)
    #     IMPORTANTLY: it doesn't matter what is specified in the list form; we DO NOT ALLOW
    #     NULL SKIPPING in the list form. So all columns will be read.
    if (!is.null(colClasses) && !is.list(colClasses)) {
        if (is.character(colClasses)) {
            new.col.classes <- rep('NULL', length(header))
            new.col.classes[seq_along(colClasses)] <- colClasses
        } else {
            stop('colClasses must either be a character vector or a list')
        }
        cut.command <- paste0('cut -f', paste(which(new.col.classes != 'NULL'), collapse=','))
        command <- paste(command, "|", cut.command)
    } 

    system(command, intern=TRUE)
}


#' Parse text lines into a data.table in chunks
#'
#' Parses tab-separated lines with [data.table::fread()], one chunk of
#' `nlines.per.chunk` lines at a time, and binds the chunks together.
#' [read_tabix_data()] uses it because a single `fread()` of a very large
#' character vector can stop early with a warning and silently lose rows.
#'
#' Any warning from `fread()` is turned into an error, so that a partly
#' read table is never returned. Chunking does not remove the limit
#' entirely: a chunk with very many columns can still be too large. The
#' SCAN2 pipeline avoids this by reading the genome in small regions or
#' only a few samples' columns.
#'
#' Empty `data` gives a zero-row table with the header's columns.
#'
#' @param header The tab-separated column name line.
#' @param data A character vector of tab-separated data lines, without the
#'   header.
#' @param nlines.per.chunk Number of lines parsed per `fread()` call.
#' @param ... Passed to [data.table::fread()], e.g. `colClasses`.
#' @return A data.table with the header's columns and one row per line.
#' @family reading input tables
#' @template ai-note
#' @export
#' @examples
#' lines <- c("22\t100\tA", "22\t200\tC", "22\t300\tG")
#' chunked_fread(header="chr\tpos\trefnt", data=lines, nlines.per.chunk=2)
#' chunked_fread(header="chr\tpos", data=character(0))
chunked_fread <- function(header, data, nlines.per.chunk=1e6, ...) {
    # data.table::fread() fails sometimes on very large datasets.
    #
    # For example, in our crossbred mouse cell line data (44676520 lines),
    #
    # > ret <- fread(text=c(header, data), header=TRUE)
    # |--------------------------------------------------|
    # |==================================================|
    # Warning message:
    # In fread(text = c(header, data), header = TRUE) :
    #   Stopped early on line 24132069. Expected 22 fields but found 0. Consider fill=TRUE and comment.char=. First discarded non-empty line: <<chr9  68361809    rs229061630 C   T   60.00   0.000   0/1 9   11  0/1 27  17  0/1 25  28  0/1 23  13  0/1 19  27>>
    #
    # This line is fully formed with correct separators, newlines and number of columns. So
    # are all lines adjacent to it. Using fill=TRUE as suggested results in a data.table
    # with an NA row.
    #
    # When fread() is called with a character vector, it internally writes the
    # vector to a file in TMPDIR and then reads that file using the usual logic.
    # So the failure might be related to disk space in TMPDIR. I'd very much
    # prefer not to spill `data` to disk, but changing that now might be too
    # upsetting.
    #
    # -----------------------------------------------
    #             WARNING WARNING WARNING
    #
    # The fread() error above can still happen with chunked_fread(). The error happens
    # when a character vector is "too long" (R reports something like 2^32-1 bytes),
    # so even when limiting to 1 million lines, a table with very many columns could
    # still exceed the byte limit. In my experience, an integrated table with 45 cells
    # and 2 bulks exceeds the byte limit by line #4035163. So one would expect that
    # the limit would be hit at line #1,000,000 around ~4-fold more single cells (=180).
    #
    # The SCAN2 pipeline happens to sidestep this issue by analyzing the genome in
    # small chunks (5-10 MB for most pipelines), which means only ~1/300th of a table's
    # rows are read in at once or by analyzing specific samples, which throws away
    # all columns except a fixed number of column metadata (<30 columns) and 3 columns
    # for single cell and bulk.
    #
    # For these reasons, we promote warning()s in fread() to error()s with options(warn).
    #
    #             WARNING WARNING WARNING
    # -----------------------------------------------
    ret <- data.table()
    trows <- length(data)

    # If there are no lines in the tabix file corresponding to region (or just
    # no lines at all), then scanTabix returns character(0). fread() doesn't
    # like this, so replace it with an empty string.
    # Must set data to '' AFTER calculating trows because data='' has length 1.
    if (length(data) == 0)
        data <- ''

    # repeat...break is the closest R has to a do-while loop.
    # allows length(data)==0 case to be handled.
    repeat {
        from <- nrow(ret) + 1
        to <- min(trows, nrow(ret) + nlines.per.chunk)
        # when data is empty, from=1, to=0, which works: ""[1:0] == ""
        # warn=2 treats any warning as an error; the old setting is restored
        # even if fread() fails.
        ret <- rbind(ret, withr::with_options(list(warn=2),
            data.table::fread(text=c(header, data[from:to]), header=TRUE, ...)))
        if (nrow(ret) >= trows)
            break
    }

    # There is a strange special case in data.table::fread where if there is only
    # a single column and no data (data=''), then instead of resolving to an empty,
    # one column data.table, it produces a 1 row data.table with NA as the column.
    # Handle this case by removing the row.
    if (length(data) == 1 && length(strsplit(header, '\t')[[1]]) == 1) {
        if (data == '') {
            ret <- ret[-1]
        }
    }

    ret
}


#' Read a tabix-indexed table into a data.table
#'
#' Reads a bgzipped, tabix-indexed tab-separated table (such as the GATK,
#' phasing, CIGAR, binned count and covariate tables made by the SCAN2
#' pipeline) into a data.table, optionally only one genomic region and only
#' some columns. SCAN2 reads all of its input tables this way.
#'
#' The column names come from the last header line (lines starting with
#' `#`), with the leading `#` removed; `read_tabix_header()` reads them.
#'
#' `region` must be a single interval. If its chromosome is not in the file,
#' an empty table with the right columns is returned instead of an error.
#' Tabix returns every record that overlaps the region, so an indel starting
#' just before the region can appear in two neighboring regions; rows whose
#' `pos` is outside the region are removed, with a message. Tables without a
#' `pos` column are not trimmed.
#'
#' `colClasses` can be a character vector with one type per column, in file
#' order: columns typed `"NULL"`, or beyond the end of the vector, are not
#' read. To save memory with tables of many cells, they are dropped with
#' `cut` before parsing. It can also be a list in the [data.table::fread()]
#' form (e.g. `list(character=c("chr", "refnt"))`), but then all columns
#' are read.
#'
#' `read_tabix_data()` reads the file in-process with htslib, and drops
#' unread columns before parsing. The original reader, which runs `tabix`
#' and `cut` through [system()] and gives the same table, is used instead
#' when `options(scan2.tabix.reader = "system")` is set.
#'
#' `tabix_read_only_cols()` returns the raw lines. It runs shell commands:
#' `tabix` for a region (the tabix program must be installed; Rsamtools is
#' not enough) or `gunzip` and `grep` for the whole file, piped through
#' `cut` when columns are dropped. It assumes a one-line header.
#'
#' @param path Path to a bgzipped table with a tabix index (`.tbi`).
#' @param header The tab-separated column name line. Read from the file if
#'   missing.
#' @param region A [GenomicRanges::GRanges] with one interval, or `NULL` to
#'   read the whole file.
#' @param colClasses Column types; see Details. `NULL` reads all columns
#'   with types guessed by [data.table::fread()].
#' @param quiet If `FALSE`, print the number of lines read.
#' @param ... Passed to [data.table::fread()] through [chunked_fread()].
#' @param tf An open [Rsamtools::TabixFile].
#' @return `read_tabix_data()`: a data.table, with zero rows if nothing is
#'   in the region. `read_tabix_header()`: one string of tab-separated
#'   column names. `tabix_read_only_cols()`: a character vector of data
#'   lines.
#' @family reading input tables
#' @template ai-note
#' @export
#' @examples
#' path <- system.file("extdata", "legacy_tiny_gc_content_bins.tab.gz", package="scan2")
#' d <- read_tabix_data(path)
#' head(d)
#'
#' tf <- Rsamtools::TabixFile(path)
#' open(tf)
#' read_tabix_header(tf)
#' close(tf)
#'
#' # Reading a region needs the tabix program
#' if (nzchar(Sys.which("tabix"))) {
#'     r <- GenomicRanges::GRanges("22:30000001-30010000")
#'     read_tabix_data(path, region=r, colClasses=c("character", "integer"),
#'         quiet=FALSE)
#' }
read_tabix_data <- function(path, header, region=NULL, colClasses=NULL, quiet=TRUE, ...)
{
    # region can only be a GRanges object with a single interval for the moment
    # (we just don't have any other use cases currently).
    if (missing(header)) {
        # support binary VCFs (.bcf), which use a .csi index rather than .tbi.
        # UPDATE: although the tabix command line utility works with .bcf/.csi files,
        # Rsamtools::TabixFile does not. 
        #tf <- Rsamtools::TabixFile(path, index=paste(path, ifelse(file_ext(path) == 'bcf', 'csi', 'tbi'), sep='.'))
        tf <- Rsamtools::TabixFile(path)
        open(tf)
        header <- read_tabix_header(tf)
        close(tf)
    }

    # The default reader is compiled (htslib, src/tabix_read.c) and gives the
    # same table as the original one, which runs tabix through system() and
    # is kept for comparison: option scan2.tabix.reader='system'.
    if (identical(getOption('scan2.tabix.reader', 'htslib'), 'system'))
        return(read_tabix_data_system(path=path, header=header, region=region,
            colClasses=colClasses, quiet=quiet, ...))

    # the columns to read, as tabix_read_only_cols() selects them
    cols <- NULL
    if (!is.null(colClasses) && !is.list(colClasses)) {
        if (!is.character(colClasses))
            stop('colClasses must either be a character vector or a list')
        cols <- which(colClasses != 'NULL')
    }

    # A chromosome that is not in the tabix file gives a 0-row table.
    region.string <- NULL
    missing.chrom <- FALSE
    if (!is.null(region)) {
        if (length(region) > 1)
            stop('region must contain only a single interval')
        tf <- Rsamtools::TabixFile(path)
        open(tf)
        chrs.in.file <- Rsamtools::seqnamesTabix(tf)
        close(tf)
        missing.chrom <- !all(unique(seqnames(region)) %in% chrs.in.file)
        region.string <- sprintf('%s:%d-%d', seqnames(region)[1], start(region)[1], end(region)[1])
    }

    if (!is.null(colClasses) && !is.list(colClasses)) {
        header <- paste(strsplit(header, '\t')[[1]][seq_along(colClasses)][colClasses != 'NULL'], collapse='\t')
        colClasses <- colClasses[colClasses != 'NULL']
    }

    # chunks of at most 1e6 lines, each one string: the header and the lines,
    # each followed by a newline (what fread(text=c(header, lines)) parses)
    if (missing.chrom) {
        lines <- list(0, paste0(header, '\n\n'))
    } else {
        lines <- .Call(C_tabix_read_chunks, path, region.string,
            if (is.null(cols)) NULL else as.integer(cols), header, 1e6, PACKAGE="scan2")
    }
    if (!quiet) cat("Read", lines[[1]], 'lines\n')

    # as chunked_fread(): one fread() per chunk, warnings promoted to errors
    ret <- data.table()
    for (chunk in lines[[2]]) {
        if (is.null(colClasses))
            dt <- withr::with_options(list(warn=2), data.table::fread(text=chunk, header=TRUE, ...))
        else
            dt <- withr::with_options(list(warn=2), data.table::fread(text=chunk, header=TRUE, colClasses=colClasses, ...))
        ret <- rbind(ret, dt)
    }
    # chunked_fread()'s special case: one column and no data
    if (lines[[1]] == 0 && length(strsplit(header, '\t')[[1]]) == 1)
        ret <- ret[-1]

    # Handle a corner case that causes a site to show up in non-overlapping regions.
    # If an indel spans a region boundary, then tabix returns the indel for each region
    # spanned. E.g., an indel such as
    #     5   119999998   .   GAAAAC  G
    # starts at 119999998 and ends at 120000003. If a chunk boundary exists at 120000001,
    # then this site will be returned twice: for the chunk before and after the boundary:
    #     $ tabix mmq60.tab.gz 5:110000001-120000000|tail -n 1|cut -f1-5
    #     5   119999998   .   GAAAAC  G
    #     $ tabix mmq60.tab.gz 5:120000001-130000000|head -1|cut -f1-5
    #     5   119999998   .   GAAAAC  G
    # If we allow this, it will cause duplicates. It doesn't matter which chunk the site
    # is assigned to so long as it's consistent.
    #
    # For now, print out a notification
    if (!is.null(region)) {
        out.of.chunk.site <- ret$pos < start(region) | ret$pos > end(region)
        s <- sum(out.of.chunk.site)
        if (s > 0) {
            cat(paste0("*** INFO: removing the following ", s, " sites, (out of requested chunk bounds: ", seqnames(region)[1], ":", start(region)[1], "-", end(region[1]), "). this is normal behavior for tabix, but is not desirable."))
            print(ret[out.of.chunk.site==TRUE])
            ret <- ret[out.of.chunk.site == FALSE]
        }
    }
    
    ret
}

# The original read_tabix_data(): tabix and cut through system(), then
# chunked_fread(). Kept as the reference for the compiled reader; used when
# option scan2.tabix.reader is 'system'.
read_tabix_data_system <- function(path, header, region=NULL, colClasses=NULL, quiet=TRUE, ...)
{
    # region can only be a GRanges object with a single interval for the moment
    # (we just don't have any other use cases currently).
    if (missing(header)) {
        # support binary VCFs (.bcf), which use a .csi index rather than .tbi.
        # UPDATE: although the tabix command line utility works with .bcf/.csi files,
        # Rsamtools::TabixFile does not. 
        #tf <- Rsamtools::TabixFile(path, index=paste(path, ifelse(file_ext(path) == 'bcf', 'csi', 'tbi'), sep='.'))
        tf <- Rsamtools::TabixFile(path)
        open(tf)
        header <- read_tabix_header(tf)
        close(tf)
    }

    if (is.null(region)) {
        data <- tabix_read_only_cols(path=path, header=header, region=NULL, colClasses=colClasses) 
    } else {
        # Important: if a chromosome is requested that isn't in the Tabix file,
        # then instead of returning empty data it throws an error. The behavior
        # we'd prefer is to return a 0-row table with the same format that would
        # otherwise be returned.
        tf <- Rsamtools::TabixFile(path)
        open(tf)
        chrs.in.file <- Rsamtools::seqnamesTabix(tf)
        close(tf)
        chrs.in.region <- unique(seqnames(region))
        if (!all(chrs.in.region %in% chrs.in.file)) {
            # XXX: This (and many other things that interact with region) only
            # works for a single genomic interval.
            if (length(chrs.in.region) > 1)
                stop('read_tabix_data: multi-interval regions are not robustly supported. Some chromosomes in the requested region do not exist in the tabix file')
            else {
                data <- c()
            }
        } else {
            # otherwise, all regions were in the tabix file. go ahead with reading
            data <- tabix_read_only_cols(path=path, header=header, region=region, colClasses=colClasses) 
        }
    }

    if (!quiet) cat("Read", length(data), 'lines\n')

    # tabix_read_only_cols has already dropped any NULL colClasses
    # this function does not fully implement colClasses features as in
    # read.table and fread
    if (!is.null(colClasses)) {
        if (!is.list(colClasses)) { # Remember: our list colClasses version does not support NULL skipping
            # support the case where user only specifies a subset of colClasses
            header <- paste(strsplit(header, '\t')[[1]][seq_along(colClasses)][colClasses != 'NULL'], collapse='\t')
            colClasses <- colClasses[colClasses != 'NULL']
        }
        # header=TRUE is critical: if any column names are determined by data.table to not
        # be of type character, then the first row is NOT considered a header row. E.g.,
        # if the header contains a column name that is a number (like sample ID=1234), then
        # fread will reject the entire header line and treat it as a data line.
        ret <- chunked_fread(header=header, data=data, colClasses=colClasses, ...)
    } else {
        ret <- chunked_fread(header=header, data=data, ...)
    }

    # Handle a corner case that causes a site to show up in non-overlapping regions.
    # If an indel spans a region boundary, then tabix returns the indel for each region
    # spanned. E.g., an indel such as
    #     5   119999998   .   GAAAAC  G
    # starts at 119999998 and ends at 120000003. If a chunk boundary exists at 120000001,
    # then this site will be returned twice: for the chunk before and after the boundary:
    #     $ tabix mmq60.tab.gz 5:110000001-120000000|tail -n 1|cut -f1-5
    #     5   119999998   .   GAAAAC  G
    #     $ tabix mmq60.tab.gz 5:120000001-130000000|head -1|cut -f1-5
    #     5   119999998   .   GAAAAC  G
    # If we allow this, it will cause duplicates. It doesn't matter which chunk the site
    # is assigned to so long as it's consistent.
    #
    # For now, print out a notification
    if (!is.null(region)) {
        out.of.chunk.site <- ret$pos < start(region) | ret$pos > end(region)
        s <- sum(out.of.chunk.site)
        if (s > 0) {
            cat(paste0("*** INFO: removing the following ", s, " sites, (out of requested chunk bounds: ", seqnames(region)[1], ":", start(region)[1], "-", end(region[1]), "). this is normal behavior for tabix, but is not desirable."))
            print(ret[out.of.chunk.site==TRUE])
            ret <- ret[out.of.chunk.site == FALSE]
        }
    }
    
    ret
}
