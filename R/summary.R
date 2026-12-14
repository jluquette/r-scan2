# The summary.SCAN2 class
setClassUnion('null.or.GRanges', c('NULL', 'GRanges'))
setClassUnion('null.or.character', c('NULL', 'character'))
setClassUnion('null.or.list', c('NULL', 'list'))
setClassUnion('null.or.dt', c('NULL', 'data.table'))
setClassUnion('null.or.raw.or.dt', c('NULL', 'raw', 'data.table'))

#' The summary of a SCAN2 analysis
#'
#' A `summary.SCAN2` object is a compact version of a
#' [SCAN2][SCAN2-class] object, many times smaller. It keeps the calls, the burden and sensitivity estimates
#' and enough of the site table and model data to plot and compare cells,
#' so it is the object to keep and share for most analyses. Make one with
#' [summary()][make_summary_scan2] and read saved ones with
#' [load_summary()].
#'
#' Each slot holds the result of one `summarize_*()` function (see
#' [summarize_gatk()] and [summarize_call_mutations_and_mutburden()]). A
#' slot whose part of the analysis was not run holds a list of `NULL`s,
#' sometimes with a `message`. Large tables are stored compressed as raw
#' vectors; read them with [decompress_dt()], [decompress_spatial_sens()]
#' and [decompress_spatial_training()]. Distributions are stored as
#' frequency tables made by [approxify()].
#'
#' Printing a summary object currently shows nothing.
#'
#' @slot package.version,pipeline.version,config,region,analysis.regions,genome.string,genome.seqinfo,single.cell,bulk,sex,amplification
#'   Copied from the [SCAN2][SCAN2-class] object.
#' @slot mapd Amplification uniformity: `canonical.mapd` and a table of
#'   `mapds` at several bin sizes. See [summarize_mapd()].
#' @slot binned.counts List (`sc`, `bulk`) of GC-corrected, segmented copy
#'   number tables in 100-fold collapsed bins.
#' @slot depth.profile List of the compressed depth tables (`dptab`,
#'   `dptabs.sex`), `clamp.dp` and `mean.coverage`.
#' @slot gatk.info List with `nrows`, the number of rows of the full site
#'   table.
#' @slot gatk.calls Uncompressed table of the called and rescued sites and
#'   rescue candidates, with all columns.
#' @slot gatk.shared Compressed table of candidate sites seen in more than
#'   one cell, with a few columns; for comparing cells.
#' @slot gatk Compressed subset of the site table with all columns: somatic
#'   candidates, nearby germline training sites and resampled training
#'   sites.
#' @slot training.data Numbers of germline training sites and the
#'   approximate allele balance covariance between neighbouring sites.
#' @slot ab.fits List with the allele balance model parameters (`params`).
#' @slot ab.distn Approximate distributions of `af`, `gp.mu` and `gp.sd` at
#'   all sites and at training sites.
#' @slot mut.models Approximate distributions of the model p-values at
#'   training SNPs and indels.
#' @slot static.filters Static filter parameters and counts of candidates
#'   passing them.
#' @slot cigar.data List (`snv`, `indel`) of the CIGAR score cutoffs.
#' @slot fdr.prior.data List (`snv`, `indel`, `mode`) of the FDR prior data.
#' @slot call.mutations.and.mutburden Call counts and burdens over a grid of
#'   calling parameters. See [summarize_call_mutations_and_mutburden()].
#' @slot spatial.sensitivity Sensitivity models, their assessment, burden
#'   estimates and the compressed 1 kb sensitivity profile.
#' @slot mutsig.rescue Results of mutation signature-based rescue, or
#'   `NULL`.
#' @param object A `summary.SCAN2` object.
#' @family summary objects
#' @template ai-note
#' @rdname summary.SCAN2-class
#' @export
#' @examples
#' s <- example_scan2(summary=TRUE)
#' s@single.cell
#' s@mapd$canonical.mapd
#' str(s@training.data$n.sites)
#' head(decompress_dt(s@gatk)[, .(chr, pos, refnt, altnt, muttype, pass)])
setClass("summary.SCAN2", slots=c(
    package.version='null.or.character',
    pipeline.version='null.or.character',
    config='null.or.list',
    region='null.or.GRanges',
    analysis.regions='null.or.GRanges',
    genome.string='character',
    genome.seqinfo='null.or.Seqinfo',
    single.cell='character',
    bulk='character',
    sex='character',
    amplification='character',
    mapd='null.or.list',
    binned.counts='null.or.list',
    depth.profile='null.or.list',
    gatk.info='null.or.list',        # list of stats
    gatk.calls='null.or.dt',         # tiny uncompressed @gatk subset
    gatk.shared='null.or.raw.or.dt', # large compressed @gatk subset with minimal columns
    gatk='null.or.raw.or.dt',        # large compressed @gatk subset
    training.data='null.or.list',
    ab.fits='null.or.list',
    ab.distn='null.or.list',
    mut.models='null.or.list',
    static.filters='null.or.list',
    cigar.data='null.or.list',
    fdr.prior.data='null.or.list',
    call.mutations.and.mutburden='null.or.list',
    spatial.sensitivity='null.or.list',
    mutsig.rescue='null.or.list'
))

# summary() is base R's generic, so scan2 adds a method to it and does not
# define its own (which would mask base::summary and the Bioconductor methods).
setGeneric("summary")
#' @rdname make_summary_scan2
setMethod("summary", "SCAN2", function(object, ...) {
    make_summary_scan2(object)
})


# preserve.object - Keep the input SCAN2 `object' in tact while summarizing.  If
#                   preserve.object=FALSE, the input object will be invalid in
#                   several ways after this function completes.
#
#                   Some of the summarization methods involve updating calling
#                   parameters (like target.fdr or hard cutoffs like min depth
#                   requirements).  If preserve.object=TRUE, then these updates
#                   are performed on a copy of the input object to avoid modifying
#                   it.  Otherwise, the input object is overwritten.
#
#                   However, copying a whole-genome object in a typical human will
#                   waste 2-3 Gb of RAM, and if multi-threading is used, this
#                   duplicated RAM will also be multiplied by the number of cores
#                   used.
#
#                   The primary use of this option is to summarize a SCAN2
#                   analysis object already saved to disk, so that overwriting it
#                   (in memory) does not lose any information.

#' Summarize a SCAN2 object
#'
#' Makes the compact [summary.SCAN2][summary.SCAN2-class] object of a
#' [SCAN2][SCAN2-class] analysis, for saving, sharing, plotting and
#' comparing cells. `summary(x)` is the same as `make_summary_scan2(x)`.
#'
#' Each part of the object is summarized by its own function (see
#' [summarize_gatk()]). The slowest part is
#' [summarize_call_mutations_and_mutburden()], which recalls mutations and
#' re-estimates burden over a grid of calling parameters: about 40 minutes
#' for a ~30X human cell.
#'
#' That function changes calling parameters, so by default it works on a
#' copy of the object, which doubles memory use (more with parallel
#' workers). With `preserve.object=FALSE` it
#' works on `object` itself, which saves the memory but leaves `object`
#' invalid afterwards: use it only on an object that is also saved on disk.
#'
#' @param object A [SCAN2][SCAN2-class] object, normally after the full
#'   pipeline.
#' @param preserve.object If `TRUE`, leave `object` unchanged; see Details.
#' @param quiet If `TRUE`, print no progress messages.
#' @param ... Ignored. `summary()` always uses the defaults of
#'   `make_summary_scan2()`.
#' @return A [summary.SCAN2][summary.SCAN2-class] object.
#' @family summary objects
#' @template ai-note
#' @export
#' @examples
#' # The example summary, made by summary(example_scan2())
#' s <- example_scan2(summary=TRUE)
#' class(s)
#' s@call.mutations.and.mutburden$selected.target.fdr
#'
#' \dontrun{
#' # Takes about 30 s on the tiny example object, 40 min on a human cell
#' s <- summary(example_scan2())
#' s <- make_summary_scan2(example_scan2(), quiet=TRUE)
#' }
make_summary_scan2 <- function(object, preserve.object=TRUE, quiet=FALSE) {
    # Unfortunate - if object is loaded from disk, these data.tables cannot
    # have new columns added to them, which is necessary for summarization.
    object@binned.counts$sc <- data.table::copy(object@binned.counts$sc)
    object@binned.counts$bulk <- data.table::copy(object@binned.counts$bulk)

    # Must be run *before* code below, particularly summarize_call_mutations_and_mutburden,
    # which can change the @gatk table if preserve.object=FALSE.
    gatk.summary <- summarize_gatk(object, quiet=quiet)

    summary.object <- new("summary.SCAN2",
        package.version=object@package.version,
        pipeline.version=object@pipeline.version,
        config=object@config,
        analysis.regions=object@analysis.regions,
        region=object@region,
        genome.string=object@genome.string,
        genome.seqinfo=object@genome.seqinfo,
        single.cell=object@single.cell,
        bulk=object@bulk,
        sex=object@sex,
        amplification=object@amplification,
        mapd=summarize_mapd(object, quiet=quiet),
        binned.counts=summarize_binned_counts(object, quiet=quiet),
        depth.profile=summarize_depth_profile(object, quiet=quiet),
        gatk.info=gatk.summary$gatk.info,
        gatk.calls=gatk.summary$gatk.calls,
        gatk.shared=gatk.summary$shared.gatk,
        gatk=gatk.summary$filtered.gatk,
        training.data=summarize_training_data(object, quiet=quiet),
        ab.fits=summarize_ab_fits(object, quiet=quiet),
        ab.distn=summarize_ab_distn(object, quiet=quiet),
        mut.models=summarize_mut_models(object, quiet=quiet),
        static.filters=summarize_static_filters(object, quiet=quiet),
        cigar.data=summarize_cigar_data(object, quiet=quiet),
        fdr.prior.data=summarize_fdr_prior_data(object, quiet=quiet),
        spatial.sensitivity=summarize_spatial_sensitivity(object, quiet=quiet),
        # Compute everything before call.mutations.and.mutburden because
        # if preserve.object=TRUE, we will delete some large tables (like
        # spatial.sensitivity$data and binned.counts) to save memory before
        # multithreading.
        call.mutations.and.mutburden=summarize_call_mutations_and_mutburden(object, preserve.object=preserve.object, quiet=quiet),
        mutsig.rescue=summarize_mutsig_rescue(object, quiet=quiet)
    )
}

setValidity("summary.SCAN2", function(object) {
    return(TRUE)
})

#' @rdname summary.SCAN2-class
setMethod("show", "summary.SCAN2", function(object) {
})


# Compress/decompress data.tables (and matrices) stored in summary objects.
#
# Summaries are written with qs2. Summaries made before scan2 2.0 were
# compressed with qs, which was archived on CRAN and cannot be read by qs2.
# Those are still read when qs is installed; otherwise the summary must be
# re-created from the full SCAN2 object.

#' Compress tables stored in summary objects
#'
#' `compress_dt()` serializes and compresses a table (or any R object) into
#' a raw vector; `decompress_dt()` restores it. Summary objects store their
#' large tables this way, so use `decompress_dt()` to read them, e.g.
#' `decompress_dt(s@gatk)`.
#'
#' Compression uses [qs2::qs_serialize()]. Summaries made by scan2 before
#' 2.0 were compressed with the `qs` package, which was archived on CRAN.
#' `decompress_dt()` recognizes these by their header and reads them with
#' `qs` if it is installed; otherwise it stops and suggests installing `qs`
#' or re-creating the summary from the full SCAN2 object.
#'
#' Both functions return their input unchanged if it is already in the
#' target form (a raw vector for `compress_dt()`, a data.table for
#' `decompress_dt()`), so they are safe to call twice.
#'
#' @param x For `compress_dt()`, the object to compress. For
#'   `decompress_dt()`, a raw vector made by `compress_dt()`, or a
#'   data.table.
#' @return `compress_dt()`: a raw vector. `decompress_dt()`: the original
#'   object.
#' @family summary objects
#' @template ai-note
#' @export
#' @examples
#' dt <- data.table::data.table(chr="22", pos=c(30001447L, 30002130L), af=c(0.5, 0.33))
#' r <- compress_dt(dt)
#' class(r)
#' all.equal(decompress_dt(r), dt)
#'
#' s <- example_scan2(summary=TRUE)
#' decompress_dt(s@gatk)[1:3, .(chr, pos, refnt, altnt, muttype)]
compress_dt <- function(x) {
    if (is.raw(x))
        return(x)
    else
        qs2::qs_serialize(x)
}

# Both formats start with 0x0B 0x0E 0x0A; the fourth byte is 0x0C for qs.
is_qs_legacy <- function(x)
    length(x) >= 4 && identical(x[1:4], as.raw(c(0x0b, 0x0e, 0x0a, 0x0c)))

# Separate function so tests can simulate qs being absent.
has_qs <- function() requireNamespace('qs', quietly=TRUE)

#' @rdname compress_dt
#' @export
decompress_dt <- function(x) {
    if (is.data.table(x))
        return(x)

    if (is_qs_legacy(x)) {
        if (!has_qs())
            stop(paste("this summary object was made by scan2 < 2.0 and is compressed",
                "with the 'qs' package, which is not installed (qs was archived on CRAN).",
                "Either install qs (e.g., conda install -c conda-forge r-qs) or re-create the",
                "summary from the full SCAN2 object with SCAN2's scripts/summarize_object.R",
                "(which calls make.summary.scan2())."))
        return(qs::qdeserialize(x))
    }

    qs2::qs_deserialize(x)
}

# Nothing special here, just convenience to:
#   1. read a single summary if len(paths)=1
#   2. return a named list of summary objects where name=sample ID
#   3. if `paths` is missing, read all *.rda files in the current directory
#      and return those that contain only a single object of class=summary.SCAN2.
#      if there are large, non-summary.SCAN2 objects in the directory loading
#      could be seriously delayed.

#' Load saved summary objects
#'
#' Loads [summary.SCAN2][summary.SCAN2-class] objects saved with [save()]
#' in `.rda` files, one per file.
#'
#' Each file must contain exactly one object. Files whose object is not a
#' `summary.SCAN2` are skipped with a warning. With `paths` missing, every
#' `.rda` file in the working directory is loaded: this is slow if some of
#' them hold large objects such as full SCAN2 objects.
#'
#' @param paths Paths to `.rda` files. If missing, all files in the working
#'   directory whose names end in `rda`.
#' @param quiet If `TRUE`, do not print each path as it is loaded.
#' @return For one path, the summary object. Otherwise a list of summary
#'   objects named by single cell (the `@single.cell` slot), without the
#'   skipped files.
#' @family summary objects
#' @template ai-note
#' @export
#' @examples
#' s <- example_scan2(summary=TRUE)
#' f <- tempfile(fileext=".rda")
#' save(s, file=f)
#' s2 <- load_summary(f, quiet=TRUE)
#' s2@single.cell
#' names(load_summary(c(f, f), quiet=TRUE))
load_summary <- function(paths, quiet=FALSE) {
    if (missing(paths)) {
        paths <- list.files(path='.', pattern='.rda$')
    }

    ret <- lapply(paths, function (path) {
        if (!quiet)
            print(path)
        smry <- get(load(path))
        if (!is(smry, 'summary.SCAN2')) {
            warning(paste0("got non-summary.SCAN2 object at path '", path, "'.  ignoring."))
            return(NA)
        } else {
            return(smry)
        }
    })
    ret <- ret[!is.na(ret)]
    ret <- setNames(ret, sapply(ret, slot, 'single.cell'))

    if (length(paths) == 1) {
        ret <- ret[[1]]
    }
    ret
}


# Simple but lossy compression of numeric values with NA support.
#
# quantize_raw1 represents x as a single byte by mapping each x value onto a
# uniform grid of 254 equally spaced values over the range of x.  This means
# that the mantissa of the float is fairly well represented if the exponent
# range is small.  If x covers a large exponent range, then it should be
# logged before calling quantize() to better preserve accuracy.
#
# NA values are encoded specially as 255.
#
# Reduces a float vector from 8 bytes per entry to 1:
#     > object.size(z)/1e6
#     24.8 bytes
#     > qr <- quantize_raw1(z)
#     > object.size(qr)/1e6
#     3.1 bytes
#     > uqr <- unquantize_raw1(z)
#     > object.size(uqr)/1e6
#     24.8 bytes

#' Lossy compression of numeric vectors into bytes
#'
#' `quantize_raw1()` stores each value of a numeric vector in one byte and
#' `quantize_raw2()` in two, instead of 8, by rounding values onto an evenly
#' spaced grid between `a` and `b`. `unquantize_raw1()` and
#' `unquantize_raw2()` turn them back into approximate values. Summary
#' objects use them to store large tables of sensitivities and allele
#' fractions.
#'
#' `quantize_raw1()` maps `x` onto the 255 values `0, ..., 254`, so values
#' are recovered to within `(b - a)/254`; `quantize_raw2()` uses
#' `0, ..., 65534`, within `(b - a)/65534`. Values are rounded down
#' (truncated), so recovered values are never larger than the originals.
#' `NA` is stored as the largest code (255 or 65535) and restored as `NA`.
#'
#' The grid is even, so values spread over several orders of magnitude lose
#' most precision at the small end: take logs first. Values outside
#' `[a, b]` are not supported.
#'
#' `quantize_raw2()` stores each value as two bytes, low byte first, so its
#' result is twice as long as `x`: it cannot be a column of the same
#' data.table as `x`. `unquantize_raw2()` is slow, but much faster than
#' loading a full SCAN2 object.
#'
#' @param x For `quantize_raw1()` and `quantize_raw2()`, a numeric vector.
#'   For the `unquantize` functions, the raw vector they returned.
#' @param a,b Range of the grid. By default the range of `x` when
#'   quantizing, and the attributes `a` and `b` stored by the quantizing
#'   function when unquantizing.
#' @return `quantize_raw1()`: a raw vector as long as `x`.
#'   `quantize_raw2()`: a raw vector twice as long as `x`. Both have
#'   attributes `a` and `b`. The `unquantize` functions: a numeric vector of
#'   the approximate values.
#' @family summary objects
#' @template ai-note
#' @export
#' @examples
#' x <- c(0.1, 0.25, NA, 0.9)
#' q1 <- quantize_raw1(x)
#' q1
#' unquantize_raw1(q1)
#' q2 <- quantize_raw2(x)
#' length(q2)
#' unquantize_raw2(q2)
quantize_raw1 <- function(x, a=min(x, na.rm=TRUE), b=max(x, na.rm=TRUE)) {
    ret <- as.raw(ifelse(is.na(x), 255L, as.integer(254*(x-a)/(b-a))))
    attr(ret, 'a') <- a
    attr(ret, 'b') <- b
    ret
}
#' @rdname quantize_raw1
#' @export
unquantize_raw1 <- function(x, a=attr(x, 'a'), b=attr(x, 'b'))
    ifelse(x == 255L, NA, as.integer(x)/254 * (b-a) + a)


# quantize x using 2 bytes. NOTE: the returned value is twice as long as x,
# so be careful when storing it alongside other values (e.g., in a data.table).
#' @rdname quantize_raw1
#' @export
quantize_raw2 <- function(x, a=min(x, na.rm=TRUE), b=max(x, na.rm=TRUE)) {
    # map x -> i is in [0, 10,000] or 65,535 if x=NA
    i <- ifelse(is.na(x), 65535L, as.integer(65534*(x-a)/(b-a)))
    ret <- as.raw(as.vector(
        rbind(
            bitwAnd(i, 0x00FF),                 # lower byte
            bitwShiftR(bitwAnd(i, 0xFF00), 8)   # upper byte
        )
    ))
    attr(ret, 'a') <- a
    attr(ret, 'b') <- b
    ret
}
# this is really slow. the matrix version is only slightly slower than
# the current version.  however, still orders of magnitude faster than
# loading a full object.
#' @rdname quantize_raw1
#' @export
unquantize_raw2 <- function(x, a=attr(x, 'a'), b=attr(x, 'b')) {
    #ret <- colSums(matrix(as.integer(x), nrow=2)*c(1,256))/10000
    ret <- readBin(x, size=2, n=length(x)/2, what='integer', signed=FALSE)
    ifelse(ret == 65535L, NA, ret/65534 * (b-a) + a)
}


# The spatial sensitivity table is very large due to its high resolution
# (~1kb).  To avoid spending most of the summary object's memory budget,
# use a couple of tricks (including lossy compression) to reduce the table
# size >10-fold.
#
# q - the quantize.rawN lossy compression function for compressing sens numerics.

#' Compress the spatial sensitivity tables of summary objects
#'
#' The 1 kb spatial sensitivity profile and the table of germline training
#' sites are the largest tables in a summary object. These functions shrink
#' them more than 10-fold for storage in the `@spatial.sensitivity` slot of
#' a [summary.SCAN2][summary.SCAN2-class] object, and restore them.
#'
#' `compress_spatial_sens()` run-length encodes the chromosome column,
#' compresses `start` and `end` with [compress_dt()] and quantizes the
#' allele balance (`gp.mu`, `gp.sd`) and predicted sensitivity
#' (`pred.snv.maj`, `pred.snv.min`, `pred.indel.maj`, `pred.indel.min`)
#' columns with `q`, each column with its own range, before compressing
#' them. `compress_spatial_training()` does the same for a table of
#' training sites, quantizing only `af`, to one byte. Quantization is lossy:
#' see [quantize_raw1()].
#'
#' @param tab For `compress_spatial_sens()`, a tile table with columns
#'   `chr`, `start`, `end` and the six columns above (from
#'   `@spatial.sensitivity$data` of a [SCAN2][SCAN2-class] object). For
#'   `compress_spatial_training()`, a site table with columns `chr`, `pos`,
#'   `refnt`, `altnt`, `muttype`, `af`, `dp` and `training.pass`.
#' @param q Quantizing function, [quantize_raw1()] or [quantize_raw2()].
#' @param comptab A list made by the matching compressing function.
#' @param unq Unquantizing function matching `q`.
#' @return The compressing functions: a list with `chrom.rle` (an [rle()])
#'   and compressed tables `dt1` (and `dt2` for the sensitivity table). The
#'   decompressing functions: a [data.table::data.table] with the original
#'   columns, numeric values approximate.
#' @family summary objects
#' @template ai-note
#' @export
#' @examples
#' s <- example_scan2(summary=TRUE)
#' sens <- decompress_spatial_sens(s@spatial.sensitivity$predicted.sensitivity)
#' sens[!is.na(pred.snv.maj)][1:3]
#' training <- decompress_spatial_training(s@spatial.sensitivity$spatial.training)
#' training[1:3]
#'
#' # Compress the full-resolution table of a SCAN2 object
#' x <- example_scan2()
#' tab <- x@spatial.sensitivity$data[, .(chr, start, end, gp.mu, gp.sd,
#'     pred.snv.maj, pred.snv.min, pred.indel.maj, pred.indel.min)]
#' comp <- compress_spatial_sens(tab)
#' c(original=object.size(tab), compressed=object.size(comp))
compress_spatial_sens <- function(tab, q=quantize_raw2) {
    # run length encoding essentially removes this column
    list(chrom.rle=rle(tab$chr),          
        dt1=compress_dt(tab[,.(start, end)]),   # start and end are uncompressed
        # dt2 is longer than dt1 if quantize.raw2 is used (twice as long)
        dt2=compress_dt(
            data.table(
                gp.mu=q(tab$gp.mu),
                gp.sd=q(tab$gp.sd),
                pred.snv.maj=q(tab$pred.snv.maj),
                pred.snv.min=q(tab$pred.snv.min),
                pred.indel.maj=q(tab$pred.indel.maj),
                pred.indel.min=q(tab$pred.indel.min)
            )
        )
    )
}

# inverse of above function
#' @rdname compress_spatial_sens
#' @export
decompress_spatial_sens <- function(comptab, unq=unquantize_raw2) {
    dt1 <- decompress_dt(comptab$dt1)
    dt2 <- decompress_dt(comptab$dt2)
    cbind(chr=inverse.rle(comptab$chrom.rle), dt1,
        gp.mu=unq(dt2$gp.mu),
        gp.sd=unq(dt2$gp.sd),
        pred.snv.maj=unq(dt2$pred.snv.maj),
        pred.snv.min=unq(dt2$pred.snv.min),
        pred.indel.maj=unq(dt2$pred.indel.maj),
        pred.indel.min=unq(dt2$pred.indel.min))
}


#' @rdname compress_spatial_sens
#' @export
compress_spatial_training <- function(tab) {
    list(chrom.rle=rle(tab$chr),
        # we could bitpack muttype and pass, but the vast majority of memory
        # is already used by (pos, refnt, altnt, af, dp).
        dt1=compress_dt(tab[,.(pos, refnt, altnt, muttype, af=quantize_raw1(af), dp, training.pass)])
    )
}
#' @rdname compress_spatial_sens
#' @export
decompress_spatial_training <- function(comptab) {
    dt1 <- decompress_dt(comptab$dt1)
    dt1[, af := unquantize_raw1(af)]
    cbind(chr=inverse.rle(comptab$chrom.rle), dt1)
}


# approximate the vector `x` by rounding its values to `n.digits` decimal
# places and returning a tabulation of rounded values.
#
# Used to greatly reduce the memory requirement to store large observations
# (e.g., ~18MB to store the VAF of ~2M het SNP sites reduces to 68Kb with
# n.digits=3 and reproduces the distns almost exactly).
#
# N.B. two-dimensional reductions can also be made by passing x with two columns.

#' Store a distribution as a frequency table
#'
#' `approxify()` rounds values and counts each rounded value, so the
#' distribution of a large vector can be stored in little memory: the
#' allele fractions of ~2 million germline SNPs shrink from ~18 MB to
#' ~68 kB with 3 digits. `unapproxify()` expands the table back into a
#' vector of rounded values, for [quantile()], [ecdf()] and the like.
#' `approxify_to_density()` smooths the table into a density curve.
#' Summary objects store distributions this way.
#'
#' With well-chosen `n.digits`, statistics of the unapproxified vector are
#' nearly identical to those of the original. `approxify_to_density()`
#' calls [stats::density()] with the counts as weights on the interval
#' \[0, 1\], so it suits values such as allele fractions and p-values.
#'
#' @param x A numeric vector.
#' @param n.digits Number of decimal places to round to.
#' @param a,atab A table made by `approxify()`.
#' @param from,to Currently ignored: the density is always computed on
#'   \[0, 1\].
#' @param map.fn Function applied to the rounded values before smoothing,
#'   e.g. to transform them.
#' @param ... Further arguments to [stats::density()], e.g. `bw`.
#' @return `approxify()`: a [base::table()] of counts named by rounded value
#'   (`NA`s are dropped). `unapproxify()`: a numeric vector of the rounded
#'   values, sorted. `approxify_to_density()`: a list with the density's
#'   `x` and `y`.
#' @family summary objects
#' @template ai-note
#' @export
#' @examples
#' set.seed(1)
#' af <- rbeta(1e4, 10, 10)
#' a <- approxify(af, n.digits=2)
#' length(a)
#' quantile(af, c(0.1, 0.5, 0.9))
#' quantile(unapproxify(a), c(0.1, 0.5, 0.9))
#' d <- suppressWarnings(approxify_to_density(a))
#' plot(d, type="l", xlab="Allele fraction", ylab="Density")
#'
#' s <- example_scan2(summary=TRUE)
#' summary(unapproxify(s@ab.distn$training.sites$af))
approxify <- function(x, n.digits=3) {
    table(round(x, n.digits))
}

# undo the above approxify() function. allows, e.g., quantile(), density(),
# ecdf(), etc. that are nearly identical to the full dataset if `n.digits`
# was chosen well.
#' @rdname approxify
#' @export
unapproxify <- function(a) rep(as.numeric(names(a)), a)


# smooth an approxify()ed 'atab'.  map.fn() allows he 
#' @rdname approxify
#' @export
approxify_to_density <- function(atab, from, to, map.fn=identity, ...) {
    # approxify produces a table: names(atab) are the values and ret are the freqs
    freqs <- atab
    vals <- map.fn(as.numeric(names(atab)))

    density(vals, from=0, to=1, weights=freqs/sum(freqs), ...)[c('x','y')]
}


# Retain all sites that show evidence of sharing across cells (tcells>1) and
# are somatic candidates.  Resampled training sites act as a positive control
# but do NOT need to be saved here since they are saved in the filtered gatk
# table (with all columns).
#
# Unlike the filtered gatk table, this table contains a subset of the COLUMNs
# of the @gatk table.
#
# This table must not use any *single cell specific* information when choosing
# the retained rows so that all cells can be compared against each other.
#' @rdname summarize_gatk
#' @export
filter_gatk_potentially_shared <- function(object, quiet=FALSE) {
    if (!quiet) cat("Retaining shared somatic candidates with minimal covariate data..\n")
    ret <- object@gatk[(somatic.candidate==TRUE | bulk.binom.prob <= 1e-6 & bulk.af < 0.25) & (muttype=='snv'|csf.test) & tcells > 1,
        .(chr, pos, refnt, altnt, muttype, mutsig, tcells, unique.bulks, unique.donors, af, scalt, dp, abc.pv, balt, bulk.dp, resampled.training.site, pass, rescue, training.pass)]
    compress_dt(ret)
}


# The full @gatk table is too big to put in a summary object. Keep enough
# sites to allow:
#   * plotting the local region and AB model around candidate and called mutations.
#   * mutation signature-based rescue
#       - this is performed on sites that only fail lysis.fdr <= cutoff test
#
# Retain the order of the original @gatk table.
#' @rdname summarize_gatk
#' @export
filter_gatk_and_nearby_hets <- function(object, flank=2500, quiet=FALSE) {
    if (!quiet) cat("Retaining candidate sites passing static filters and nearby germline hets...\n")
    # new: try to retain mosaic sites. it is important to continue to retain all sites
    # that could be rescued by mutation signature.  the bulk.af filter
    som.idxs <- object@gatk[, which(((somatic.candidate & abc.test) | (bulk.binom.prob <= 1e-6 & bulk.af < 0.25)) & dp.test & dbsnp.test & min.sc.alt.test & (muttype == 'snv' | csf.test))]
    flt <- object@gatk[som.idxs, .(chr, pos)]
    gflt <- flank(GRanges(seqnames=flt$chr, ranges=IRanges(start=flt$pos, width=1)),
        both=TRUE, width=flank)

    gr <- GRanges(seqnames=object@gatk$chr, ranges=IRanges(start=object@gatk$pos, width=1))
    ols <- countOverlaps(gr, gflt)
    fl.idxs <- object@gatk[, which(ols > 0 & training.site == TRUE)]

    # KEEP:
    #   * all somatics sites passing above filters
    #   * all training sites within `flank` bp of an above somatic site
    #   * all resampled training sites, regardless of position
    idxs.to.keep <- sort(union(union(som.idxs, fl.idxs),
              which(object@gatk$resampled.training.site)))
    ret <- object@gatk[idxs.to.keep]
    compress_dt(ret)
}

#' Summarize one part of a SCAN2 object
#'
#' The parts of [make_summary_scan2()]: each function summarizes one part of
#' a [SCAN2][SCAN2-class] object into the corresponding slot of the
#' [summary.SCAN2][summary.SCAN2-class] object. They are rarely called
#' directly.
#'
#' | Function | Summary slot | Contents |
#' |---|---|---|
#' | `summarize_gatk()` | `gatk.info`, `gatk.calls`, `gatk`, `gatk.shared` | `nrows` of the site table; the called, rescued and rescue candidate sites (uncompressed); and the tables from the two filter functions below |
#' | `filter_gatk_and_nearby_hets()` | `gatk` | all columns for: somatic candidates consistent with the allele balance, and sites with strong bulk support at bulk allele fraction below 0.25 (possible mosaics), that pass the depth, dbSNP, alt read and (for indels) cross-sample filters; germline training sites within `flank` bp of these; and all resampled training sites. Enough to plot the region around each candidate and to rescue by mutation signature |
#' | `filter_gatk_potentially_shared()` | `gatk.shared` | a few columns for candidate (or bulk-supported) sites with alt reads in more than one cell (`tcells > 1`). Rows are chosen without single cell information, so the tables of different cells can be compared |
#' | `summarize_training_data()` | `training.data` | numbers of training SNPs and indels (also per phase and resampled), and the approximate allele balance covariance of neighbouring sites |
#' | `summarize_ab_fits()` | `ab.fits` | the allele balance model parameters |
#' | `summarize_ab_distn()` | `ab.distn` | [approxify()]d `af`, `gp.mu` and `gp.sd` at all sites and at training SNPs |
#' | `summarize_mut_models()` | `mut.models` | [approxify()]d `abc.pv`, `lysis.pv` and `mda.pv` at training SNPs and indels |
#' | `summarize_static_filters()` | `static.filters` | filter parameters, and counts of candidates passing the static filters per mutation type |
#' | `summarize_cigar_data()` | `cigar.data` | the CIGAR score cutoffs from `@excess.cigar.scores` |
#' | `summarize_fdr_prior_data()` | `fdr.prior.data` | the FDR prior data |
#' | `summarize_mapd()` | `mapd` | MAPD at several bin sizes and the canonical MAPD, from autosome and sex chromosome bins collapsed 50-fold and GC-corrected |
#' | `summarize_binned_counts()` | `binned.counts` | single cell and bulk counts collapsed 100-fold, GC-corrected and segmented ([segment_cbs()], [mimic_ginkgo()]) |
#' | `summarize_depth_profile()` | `depth.profile` | compressed depth tables, `clamp.dp` and [mean_coverage()] |
#' | `summarize_mutsig_rescue()` | `mutsig.rescue` | `@mutsig.rescue` unchanged |
#' | `summarize_spatial_sensitivity()` | `spatial.sensitivity` | tile width, model coefficients, burdens and sensitivities; assessments of the models on held-out tiles and of each covariate; and the compressed training sites and 1 kb sensitivity profile ([compress_spatial_sens()]) |
#'
#' The "canonical" MAPD is the one closest to the MAPDs SCAN2 used to
#' report, computed with ~50,000 variable-width bins genome-wide (the "50k"
#' bins of Baslan et al.).
#'
#' @param object A [SCAN2][SCAN2-class] object.
#' @param quiet If `TRUE`, print no progress messages.
#' @param flank Distance in bp around each kept somatic site within which
#'   germline training sites are kept.
#' @return A list for the summary slot, as described above. Parts of the
#'   analysis that were not run give `NULL` elements, sometimes with a
#'   `message`. `filter_gatk_and_nearby_hets()` and
#'   `filter_gatk_potentially_shared()` return tables compressed with
#'   [compress_dt()].
#' @family summary objects
#' @template ai-note
#' @keywords internal
#' @export
#' @examples
#' x <- example_scan2()
#' g <- summarize_gatk(x, quiet=TRUE)
#' g$gatk.info
#' dim(decompress_dt(g$filtered.gatk))
#' summarize_static_filters(x, quiet=TRUE)$snv
#' summarize_ab_fits(x, quiet=TRUE)$params
#' suppressWarnings(summarize_mapd(x, quiet=TRUE))$canonical.mapd
summarize_gatk <- function(object, quiet=FALSE) {
    ret <- list(gatk.info=NULL, gatk.calls=NULL, filtered.gatk=NULL, shared.gatk=NULL)
    if (!quiet) cat("Summarizing raw GATK read count table...\n")
    if (is.null(object@gatk)) {
        list(nrows=NULL)
    } else {
        ret$gatk.info <- list(nrows=nrow(object@gatk))
        ret$gatk.calls <- object@gatk[pass == TRUE | rescue == TRUE | rescue.candidate == TRUE]
        ret$filtered.gatk <- filter_gatk_and_nearby_hets(object, quiet=quiet)
        ret$shared.gatk <- filter_gatk_potentially_shared(object, quiet=quiet)
    }
    ret
}

#' @rdname summarize_gatk
#' @export
summarize_training_data <- function(object, quiet=FALSE) {
    if (!quiet) cat("Summarizing germline training sites...\n")
    ret <- list(n.sites=c(hsnps=NULL, hindels=NULL),
        hap.nrows=c(`0|1`=NULL, `1|0`=NULL),
        neighbor.cov.approx=NULL,
        neighbor.cov.approx.full=NULL,
        resampled=list(hsnps=NULL, hindels=NULL),
        message=NULL)

    if (!('training.site' %in% colnames(object@gatk))) {
        ret$message <- 'training sites not assigned'
    } else if (nrow(object@gatk[training.site==TRUE]) == 0) {
        ret$message <- '0 training sites in table'
    } else {
        # germline indels are not used for AB model training, but record the number anyway
        ret$n.sites$hsnps <- object@gatk[training.site==TRUE & muttype=='snv', length(muttype)]
        ret$n.sites$hindels <- object@gatk[training.site==TRUE & muttype=='indel', length(muttype)]
        per.hap <- object@gatk[training.site==TRUE & muttype == 'snv', .N, by=phased.gt]
        ret$hap.nrows[per.hap$phased.gt] <- per.hap$N
        ret$nrows <- object@gatk[training.site==TRUE & muttype=='snv', length(muttype)]
        ret$neighbor.cov.approx <- approx_abmodel_covariance(object, bin.breaks=10^(0:5))
        ret$neighbor.cov.approx.full <- approx_abmodel_covariance(object, bin.breaks=c(1, 10^seq(1,5,length.out=20)))
        if ('resampled.training.site' %in% colnames(object@gatk)) {
            ret$resampled$hsnps <-
                object@gatk[resampled.training.site == TRUE & muttype == 'snv', length(muttype)]
            ret$resampled$hindels <-
                object@gatk[resampled.training.site == TRUE & muttype == 'indel', length(muttype)]
        }
    }

    ret
}

#' @rdname summarize_gatk
#' @export
summarize_ab_fits <- function(object, quiet=FALSE) {
    if (!quiet) cat("Summarizing AB model parameter fits...\n")
    ret <- list(
        params=NULL,
        message=NULL
    )

    if (is.null(ab_fits(object))) {
        ret$message <- 'AB model fit not computed'
    } else {
        ret$params <- object@ab.fits
    }

    ret
}

#' @rdname summarize_gatk
#' @export
summarize_ab_distn <- function(object, quiet=FALSE) {
    if (!quiet) cat("Summarizing AB distribution...\n")
    ret <- list(
        all.sites=list(gp.mu=NULL, gp.sd=NULL),
        training.sites=list(gp.mu=NULL, gp.sd=NULL),
        message=NULL
    )

    if (is.null(object@ab.estimates)) {
        ret$message <- "allele balance estimates not computed"
    } else {
        ret$all.sites$af <- approxify(object@gatk$af)
        ret$all.sites$gp.mu <- approxify(object@gatk$gp.mu)
        ret$all.sites$gp.sd <- approxify(object@gatk$gp.sd)
        if ('training.site' %in% colnames(object@gatk) && nrow(object@gatk[training.site==TRUE]) > 0) {
            tdata <- object@gatk[training.site==TRUE & muttype == 'snv', .(af, gp.mu, gp.sd)]
            ret$training.sites$af <- approxify(tdata$af)
            ret$training.sites$gp.mu <- approxify(tdata$gp.mu)
            ret$training.sites$gp.sd <- approxify(tdata$gp.sd)
        }
    }
    ret
}

#' @rdname summarize_gatk
#' @export
summarize_mut_models <- function(object, quiet=FALSE) {
    if (!quiet) cat("Summarizing mutation models...\n")
    ret <- list(
        training.hsnps=list(abc.pv=NULL, lysis.pv=NULL, mda.pv=NULL),
        training.hindels=list(abc.pv=NULL, lysis.pv=NULL, mda.pv=NULL)
    )
    if (!is.null(object@mut.models)) {
        tdata <- object@gatk[training.site==TRUE & muttype == 'snv', .(abc.pv, lysis.pv, mda.pv)]
        ret$training.hsnps$abc.pv <- approxify(tdata$abc.pv)
        ret$training.hsnps$lysis.pv <- approxify(tdata$lysis.pv)
        ret$training.hsnps$mda.pv <- approxify(tdata$mda.pv)
        tdata <- object@gatk[training.site==TRUE & muttype == 'indel']
        ret$training.hindels$abc.pv <- approxify(tdata$abc.pv)
        ret$training.hindels$lysis.pv <- approxify(tdata$lysis.pv)
        ret$training.hindels$mda.pv <- approxify(tdata$mda.pv)
    }
    ret
}

#' @rdname summarize_gatk
#' @export
summarize_static_filters <- function(object, quiet=FALSE) {
    if (!quiet) cat("Summarizing static filters...\n")
    ret <- list(params=NULL)
    if (!is.null(object@static.filter.params)) {
        ret$params <- object@static.filter.params
    }
    for (mt in c('snv', 'indel'))
        ret[[mt]] <- table(object@gatk[muttype == mt & somatic.candidate == TRUE, static.filter], useNA='always')
    ret
}

#' @rdname summarize_gatk
#' @export
summarize_cigar_data <- function(object, quiet=FALSE) {
    if (!quiet) cat("Summarizing CIGAR data...\n")
    ret <- list(snv=NULL, indel=NULL)
    if (!is.null(object@cigar.data)) {
        ret$snv <- object@excess.cigar.scores$snv
        ret$indel <- object@excess.cigar.scores$indel
    }
    ret
}

#' @rdname summarize_gatk
#' @export
summarize_fdr_prior_data <- function(object, quiet=FALSE) {
    if (!quiet) cat("Summarizing FDR prior data...\n")
    ret <- list(snv=NULL, indel=NULL, mode=NULL)
    if (!is.null(object@fdr.prior.data)) {
        ret$snv <- object@fdr.prior.data$snv
        ret$indel <- object@fdr.prior.data$indel
        ret$mode <- object@fdr.prior.data$mode
    }
    ret
}

# The "canonical" MAPD is just the closest measurement to the MAPDs we
# used to compute using Max's MAPD script (derived from Baslan et al),
# which used their "50k" bins.  The "50k" in that number actually refers
# to the *number* of variable width bins across the genome, no the number
# of alignable basepairs per bin.  It just happens to turn out that the
# two were roughly equivalent.
#' @rdname summarize_gatk
#' @export
summarize_mapd <- function(object, quiet=FALSE) {
    if (!quiet) cat("Summarizing MAPDs...\n")
    ret <- list(canonical.mapd=NULL, mapds=NULL)
    if (!is.null(object@binned.counts)) {
        chroms.to.use <- c(get_autosomes(object), get_sex_chroms(object))
        ret$mapds <- compute_mapds(object@binned.counts$sc[chr %in% chroms.to.use])
        bc.50k <- collapse_binned_counts(binned.counts=object@binned.counts$sc[chr %in% chroms.to.use], n.bins=50)
        bc.50k <- gc_correct(bc.50k)
        ret$canonical.mapd <- compute_mapd(bc.50k$ratio.gcnorm)
    }
    ret
}

#' @rdname summarize_gatk
#' @export
summarize_binned_counts <- function(object, quiet=FALSE) {
    if (!quiet) cat("Summarizing binned counts...\n")
    ret <- list(sc=NULL, bulk=NULL)
    if (!is.null(object@binned.counts)) {
        chroms.to.use <- c(get_autosomes(object), get_sex_chroms(object))
        ret$sc <- gc_correct(collapse_binned_counts(object@binned.counts$sc[chr %in% chroms.to.use], 100))
        ret$sc <- segment_cbs(ret$sc, genome.string=object@genome.string, method='garvin')
        ret$sc <- mimic_ginkgo(ret$sc)
        ret$bulk <- gc_correct(collapse_binned_counts(object@binned.counts$bulk[chr %in% chroms.to.use], 100))
        ret$bulk <- segment_cbs(ret$bulk, genome.string=object@genome.string, method='garvin')
        ret$bulk <- mimic_ginkgo(ret$bulk)
    }
    ret
}

#' @rdname summarize_gatk
#' @export
summarize_depth_profile <- function(object, quiet=FALSE) {
    if (!quiet) cat("Summarizing per-basepair depth profile...\n")
    ret <- list(dptab=NULL, dptabs.sex=NULL, clamp.dp=NULL)
    if (!is.null(object@depth.profile)) {
        ret$dptab <- compress_dt(object@depth.profile$dptab)
        ret$dptabs.sex <- lapply(object@depth.profile$dptabs.sex, compress_dt)
        ret$clamp.dp <- object@depth.profile$clamp.dp
        ret$mean.coverage <- mean_coverage(object)
    }
    ret
}

#' @rdname summarize_gatk
#' @export
summarize_mutsig_rescue <- function(object, quiet=FALSE) {
    if (!quiet) cat("Summarizing mutation signature-based rescue..\n")
    # Just return the whole thing, even if NULL
    object@mutsig.rescue
}


# Summarize the called mutations and various metrics concerning total mutation
# burden.
#
# Additionally, vary the target.fdr and min.sc.dp parameters and also summarize
# mutation calls and burden. This can help users determine if:
#   1. the target.fdr value is good,
#   2. the mutation burden estimate is stable
#   3. whether the restriction on bulk.alt reads is limiting somatic discovery
#       -> IMPORTANT: when increasing bulk.alt from 0 to any >0 value, SCAN2 also
#          changes the behavior of bulk.gt filtering. Normally, bulk.gt=0/0 is
#          required, but when alt reads are allowed in bulk this is relaxed to
#          bulk.gt=0/0 or 0/1.
#
# Using default values on ~30X data, this takes around 40 minutes to compute.
# The size of the summary depends largely on the number of true mutations in the
# single cell. For a single neuron with ~550 mutation calls with default parameters,
# the summary tables require ~4MB of RAM.  This will probably scale close to linearly
# with the number of mutation calls.
#
# Requires 2-3x the memory footprint of a SCAN2 object since a copy must be made
# (to avoid altering the original object).
#
# TODO: another very useful parameter to vary is max.bulk.alt. Standard SCAN2 somatic
# calling (at time of writing) does not allow any alt reads in bulk, but this can be
# changed by the user for a at least a couple of good reasons:
#   1. if clonal mutations (which may be present in bulk) are of interest.
#   2. to avoid rejecting somatic mutations that are supported in bulk due to
#      random sequencing error. for very high depth bulks (like 200x), the rate of
#      Illumina sequencing errors (~0.5%) means there will be, on average, one error
#      read at every somatic candidate. if the base caused by a sequencing error is
#      uniformly random, then 1/3 of all SNVs could be rejected this way. in the
#      limit of extreme matched bulks (1000X+), almost all SNVs could be rejected.
#
# preserve.object - If TRUE, perform summarization on a copy of `object'.  Otherwise,
#      `object' will be overwritten.  Because SCAN2 objects are so large (~2-3 Gb for
#      a full human genome), it can make sense to not duplicate the object if, e.g.,
#      we are just summarizing an object that is already saved to disk.
# params.to.test - list of named parameters (which must be valid parameter names
#      for static.filter.params) and vectors of values to test.  All possible paramter
#      combinations will be tested.  Default calling parameters are included to allow
#      sanity checking (i.e., that summaries from this function match the actual SCAN2
#      results).
# target.fdrs - target.fdr is notably *not* included with the parameters in
#      params.to.test. This is because target.fdr does not change the somatic candidate
#      set like the other parameters, which means that the FDR heuristics need not be
#      recalculated when changing target.fdr.

#' Summarize calls and burden over a grid of calling parameters
#'
#' Records the calls and mutation burden of a [SCAN2][SCAN2-class] object,
#' and recomputes them for every combination of a grid of static filter
#' parameters and target FDRs. This shows whether the chosen target FDR is
#' good and whether the burden estimate is stable, and whether requiring no
#' alt reads in the bulk limits somatic discovery. It fills the
#' `call.mutations.and.mutburden` slot of a
#' [summary.SCAN2][summary.SCAN2-class] object.
#'
#' For each combination of `params.to.test`, the static filter parameters
#' of both SNVs and indels are changed by [update_static_filter_params()],
#' which reruns the steps that depend on them; then [vary_target_fdr()]
#' recalls mutations and recomputes the burden at each of `target.fdrs`.
#' The target FDR is varied separately because it does not change the
#' candidate set, so the FDR estimates need not be recomputed.
#'
#' The default grid is `max.bulk.alt` 0 to 3 times four or five values of
#' `min.sc.dp`: the larger of the SNV and indel settings, and evenly spaced
#' values from the smaller one up to the 75th percentile of depth at
#' training sites. Both SNV and indel cutoffs are included so that both
#' have a summary. Allowing bulk alt reads also relaxes the bulk genotype
#' requirement from 0/0 to 0/0 or 0/1.
#'
#' With default values this takes about 40 minutes for a ~30X human cell,
#' and the result needs a few MB for a cell with ~550 calls, growing about
#' linearly with the number of calls. With `preserve.object=TRUE` a copy of
#' `object` is made, which takes 2-3 times the memory of the object.
#' Progress is reported with progressr, if handlers are set.
#'
#' @param object A [SCAN2][SCAN2-class] object with called mutations.
#' @param params.to.test Named list of static filter parameters (names as
#'   in [parse_static_filter_params()]) and the values to try. All
#'   combinations are tested.
#' @param target.fdrs Target FDRs to try for each combination.
#' @param preserve.object If `TRUE`, work on a copy so that `object` is not
#'   changed. If `FALSE`, `object`'s calls and parameters are overwritten;
#'   use only when `object` is also saved on disk.
#' @param quiet If `TRUE`, print no progress messages.
#' @return A list. If mutations were called: `suppress.shared.indels` and
#'   `suppress.all.indels` (see [call_mutations()]), `mutburden` (the
#'   object's own burden), `selected.target.fdr`, and `metrics` and `calls`,
#'   [data.table::data.table]s stacking the [vary_target_fdr()] results for
#'   all combinations, with the tested parameters as the first columns.
#'   Otherwise these elements are `NULL`.
#' @family summary objects
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' # A small grid; the tiny example data give NA burdens with warnings
#' r <- suppressWarnings(summarize_call_mutations_and_mutburden(x,
#'     params.to.test=list(min.sc.dp=6, max.bulk.alt=0:1),
#'     target.fdrs=c(0.01, 0.1), quiet=TRUE))
#' r$metrics[, .(min.sc.dp, max.bulk.alt, target.fdr, muttype, n.pass, burden)]
summarize_call_mutations_and_mutburden <- function(object,
    params.to.test=list(
        # important: must include both SNV and indel cutoffs here or else there won't be a summary
        # applicable to indel performance.
        min.sc.dp=sort(c(max(object@static.filter.params$snv$min.sc.dp, object@static.filter.params$indel$min.sc.dp),
                       unique(as.integer(seq(min(object@static.filter.params$snv$min.sc.dp, object@static.filter.params$indel$min.sc.dp), quantile(object@gatk[training.site==TRUE]$dp, probs=0.75), length.out=4))))),
        max.bulk.alt=c(0:3)),                     # 0 is default
        # max.bulk{af,binom.prob} don't make sense for a typical user;
        # they're both only interesting when trying to call clonal mutations,
        # which is a non-standard use of SCAN2.
        # exclude.dbsnp is also not particularly interesting.
        #max.bulk.af=c(0.5, 1),                  # 1 is default (=no filtration)
        #max.bulk.binom.prob=c(10^-c(8:6), 1),   # 1 is default (=no filtration)
        #exclude.dbsnp=c(TRUE, FALSE)),
    target.fdrs=10^seq(-5,0,length.out=20), preserve.object=TRUE, quiet=FALSE)
{
    if (!quiet) cat("Summarizing mutation calls and burden extrapolation...\n")
    ret <- list(suppress.shared.indels=NULL, suppress.all.indels=NULL, metrics=NULL, calls=NULL)
    if (!is.null(object@call.mutations)) {
        ret$suppress.shared.indels <- object@call.mutations$suppress.shared.indels
        ret$suppress.all.indels <- object@call.mutations$suppress.all.indels
        # copy the original mutburden object since the parameters used are not guaranteed
        # to be in the params.to.test grid
        ret$mutburden <- object@mutburden

        # Record the user-selected target.fdr before analyzing other target.fdrs
        ret$selected.target.fdr <- object@call.mutations$target.fdr

        # copy: don't change the object we're summarizing. data.tables update by reference.
        object.copy <- object
        if (preserve.object)
            object.copy <- data.table::copy(object)

        param.grid <- expand.grid(params.to.test, KEEP.OUT.ATTRS=FALSE)
        # assume progressr::handlers(global=TRUE)
        global.p <- progressr::progressor(along=seq_len(nrow(param.grid)))
        metrics.and.calls <- lapply(seq_len(nrow(param.grid)), function(i) {
            this.params <- param.grid[i,,drop=TRUE]  # creates a list(name1=val_i, name2=val_i, ...)
            param.string <- paste0(names(this.params), '=', this.params, collapse=' ')

            global.p(amount=0, class='sticky',
                message=paste0('starting update.static.filter.params, param.string=', param.string))
            object.copy <- update_static_filter_params(object.copy,
                new.params=list(snv=this.params, indel=this.params), quiet=2)

            global.p(amount=0, class='sticky',
                message=paste0('starting vary.target.fdr(', length(target.fdrs), '). param.string=', param.string))
            ret <- vary_target_fdr(object.copy, target.fdrs=target.fdrs, make.copy=FALSE, progress=FALSE)

            global.p(amount=0, class='sticky', message=paste0('finished. param.string=', param.string))
            gg <- gc()
            global.p(amount=0, class='sticky',message=sprintf('gc: used %f, max used %f',
                sum(gg[,2]), sum(gg[,6])))
            global.p(amount=1)

            # Annotate the collected calls and metrics with the parameters used
            ret$metrics <- cbind(as.data.table(this.params), ret$metrics)
            ret$calls <- cbind(as.data.table(this.params), ret$calls)
            ret
        })

        # Now stack the list of `metrics` tables 
        ret$metrics <- rbindlist(lapply(metrics.and.calls, `[[`, 'metrics'))
        # ditto for `calls` tables
        ret$calls <- rbindlist(lapply(metrics.and.calls, `[[`, 'calls'))
    }
    ret
}

#' @rdname summarize_gatk
#' @export
summarize_spatial_sensitivity <- function(object, quiet=FALSE) {
    if (!quiet) cat("Summarizing spatial sensitivity...\n")
    ret <- list(tilewidth=NULL, neighborhood.tiles=NULL)
    ss <- object@spatial.sensitivity
    if (!is.null(ss)) {
        ret$tilewidth <- ss$tilewidth
        ret$neighborhood.tiles <- ss$neighborhood.tiles
        ret$somatic.sensitivity <- ss$somatic.sensitivity
        ret$burden <- ss$burden
        ret$model.coefs <- ss$models   # This *should* be OK since the model is replaced by coef()

        # Compare the predicted sensitivity and measured sensitivity (at hSNPs)
        # for tiles held out of model fitting.
        ret$model.assessment <- setNames(mapply(function(muttype, alleletype)
            assess_predicted_somatic_sensitivity(object, muttype=muttype, alleletype=alleletype),
            c('snv', 'snv', 'indel', 'indel'), c('maj', 'min', 'maj', 'min'),
            SIMPLIFY=FALSE),
            c("snv.maj", 'snv.min', 'indel.maj', 'indel.min'))

        # Record how the various model covariates correspond to sensitivity
        # Note there is both predicted sensitivity and measured sensitivity at hSNPs
        #
        # all models use the same covariates, so just get names from the first
        # the first covariate is the intercept. Remove it.
        ret$covariate.assessment <- data.table::rbindlist(lapply(rownames(ret$model.coefs[[1]])[-1],
                function(cov.name) assess_covariate(cov=cov.name, object=object)))

        # Compressed table of passing training sites with the minimal set of covariates
        # necessary for building location-specific sensitivity adjustment tracks.
        ret$spatial.training <- compress_spatial_training(
            object@gatk[training.site == TRUE, .(chr, pos, refnt, altnt, muttype, af, dp, training.pass)]
        )

        # Keep a compressed 1kb resolution spatial sensitivity profile (~140MB raw, ~70M compressed)
        # N.B. it would save ~20M (compressed) to delete the chr,start,end columns and require them
        # to match whatever tile.genome returns. Seems the space tradeoff isn't worth making things
        # more brittle.
        ret$predicted.sensitivity <-
            compress_spatial_sens(ss$data[,.(chr,start,end,gp.mu,gp.sd,pred.snv.maj,pred.snv.min,pred.indel.maj,pred.indel.min)])
    }
    ret
}
