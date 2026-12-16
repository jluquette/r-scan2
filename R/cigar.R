# Functions for dealing with the CIGAR I/D and H/S filters.


#' Empirical CIGAR scores of sites against a null set
#'
#' Scores how unusual each test site's rate of indel (`which="id"`) or
#' clipping (`which="hs"`) CIGAR operations is, compared with a null set of
#' germline het sites. The score is the fraction of null sites whose bulk
#' rate and single cell rate are both at least the test site's. A site with
#' many more such operations in the single cell than in the bulk gets a
#' score near 0. [compute_excess_cigar_scores()] uses these scores for the
#' CIGAR filters.
#'
#' The rates are the `*.score.x` (bulk) and `*.score.y` (single cell)
#' columns made by [compute_cigar_scores()]. Each score is a count of null
#' sites divided by a count of null sites, so the counts are made for all
#' test sites at once by sorting, in compiled code: the time grows as
#' `(n + m) log m` for `n` test and `m` null sites, not `n * m`. Results are
#' exactly those of comparing every test site with every null site as R
#' would (`mean(xt >= x & yt >= y, na.rm=TRUE)`). `NA` rates among the null
#' sites are ignored. Outside legacy mode, a site with no reads in the
#' single cell or bulk CIGAR counts gets 0, which usually fails the filter. In
#' legacy mode, as in the original SCAN2, such a site has `NaN` rates and
#' gets `NaN`.
#'
#' @param training The null set: a data.frame with columns
#'   `<which>.score.x` and `<which>.score.y`.
#' @param test The sites to score: a data.frame with the same columns plus
#'   `dp.cigars` and `dp.cigars.bulk`.
#' @param which `"id"` for insertions and deletions, `"hs"` for hard and
#'   soft clips.
#' @param legacy If `TRUE`, do not special-case sites with no CIGAR reads,
#'   matching the original SCAN2.
#' @param quiet Unused; kept for compatibility.
#' @return A numeric vector of scores in `[0, 1]`, one per row of `test`
#'   (`NA` or `NaN` where the site's counts are missing); `numeric(0)` if
#'   `test` has no rows.
#' @family cigar filters
#' @keywords internal
#' @template ai-note
#' @export
#' @examples
#' set.seed(1)
#' null <- data.frame(id.score.x=runif(200, 0, 0.05), id.score.y=runif(200, 0, 0.05))
#' test <- data.frame(id.score.x=c(0.01, 0), id.score.y=c(0.01, 0.2),
#'     dp.cigars=30, dp.cigars.bulk=40)
#' cigar_emp_score(null, test, which="id", quiet=TRUE)   # the 2nd site is unusual
cigar_emp_score <- function (training, test, which = c("id", "hs"), legacy=FALSE, quiet=FALSE) {
    which <- match.arg(which)
    x <- as.double(test[[paste0(which, ".score.x")]])
    n <- length(x)
    .Call(C_cigar_emp_scores,
        as.double(training[[paste0(which, ".score.x")]]),
        as.double(training[[paste0(which, ".score.y")]]),
        x, as.double(test[[paste0(which, ".score.y")]]),
        if (legacy) numeric(n) else as.double(test$dp.cigars),
        if (legacy) numeric(n) else as.double(test$dp.cigars.bulk),
        as.logical(legacy), PACKAGE="scan2")
}


# The R implementation that cigar_emp_score() replaces: one mean() over the
# whole null set per test site. Kept for tests that check the compiled code
# against it.
cigar_emp_score_r <- function (training, test, which = c("id", "hs"), legacy=FALSE, quiet=FALSE) {
    # N.B. mismatches, as would be caused by a somatic SNV, generate an M CIGAR
    # op, so the bulk and single cell should not have different CIGAR profiles.
    # However, a somatic indel *does* generate an I or D OP that would not be
    # seen in the bulk. So this filter is not well-designed for indels; yet it
    # is still applied.
    #
    # Currently, several CIGAR scoring operations cannot be applied to chunked
    # objects, so we are stuck using relatively slow calculations and small
    # training sets.
    xt <- training[[paste0(which, ".score.x")]]
    yt <- training[[paste0(which, ".score.y")]]
    x <- test[[paste0(which, ".score.x")]]
    y <- test[[paste0(which, ".score.y")]]

    progressr::with_progress({
        if (!quiet) p <- progressr::progressor(along=1:(length(x)/100))
        # in legacy mode, NA and NaN values in x or y weren't caught
        if (legacy) {
            ret <- future.apply::future_mapply(function(dp, bulkdp, x, y, i) {
                if (!quiet && i %% 100 == 1) p()
                mean(xt >= x & yt >= y, na.rm = TRUE)
            }, test$dp.cigars, test$dp.cigars.bulk, x, y, seq_along(x))
        } else {
            ret <- future.apply::future_mapply(function(dp, bulkdp, x, y, i) {
                if (!quiet && i %% 100 == 1) p()
                ifelse(dp == 0 | bulkdp == 0, 0,
                    mean(xt >= x & yt >= y, na.rm = TRUE))
            }, test$dp.cigars, test$dp.cigars.bulk, x, y, seq_along(x))
        }
    }, enable=!quiet)

    # future_mapply returns list() when x is length 0. make this a 0-length
    # numeric so quantile() doesn't fail on it later.
    if (length(ret) == 0)
        return(numeric(0))
    else
        return(ret)
}


#' Rates of indel and clipping CIGAR operations
#'
#' Adds the per-site rates of indel (I/D) and clipping (H/S) CIGAR
#' operations among reads, in the single cell and in the bulk, to a table of
#' CIGAR operation counts. These rates are the inputs of
#' [cigar_emp_score()].
#'
#' @param cigar.data A [data.table::data.table] with the count columns
#'   `ID.cigars`, `HS.cigars` and `dp.cigars` (single cell) and
#'   `ID.cigars.bulk`, `HS.cigars.bulk` and `dp.cigars.bulk` (bulk), as
#'   joined by [add_cigar_data()]. Modified by reference.
#' @return `cigar.data`, invisibly, with columns `id.score.y` and
#'   `hs.score.y` (single cell rates) and `id.score.x` and `hs.score.x`
#'   (bulk rates) added. A rate is `NaN` where the depth is 0.
#' @family cigar filters
#' @keywords internal
#' @template ai-note
#' @export
#' @examples
#' cd <- data.table::data.table(ID.cigars=c(1, 0), HS.cigars=c(0, 4), dp.cigars=c(30, 20),
#'     ID.cigars.bulk=c(0, 0), HS.cigars.bulk=c(0, 1), dp.cigars.bulk=c(40, 25))
#' compute_cigar_scores(cd)
#' cd
compute_cigar_scores <- function(cigar.data) {
    cigar.data[, c('id.score.y', 'id.score.x', 'hs.score.y', 'hs.score.x') :=
        list(ID.cigars / dp.cigars,
             ID.cigars.bulk / dp.cigars.bulk,
             HS.cigars / dp.cigars,
             HS.cigars.bulk / dp.cigars.bulk)]
}


#' Read a table of CIGAR operation counts
#'
#' Reads the per-site counts of CIGAR operations made by the SCAN2
#' pipeline from one BAM (single cell or bulk). Used by [add_cigar_data()].
#'
#' The table must be bgzipped and tabix-indexed, with 7 columns: `chr`,
#' `pos`, `M.cigars`, `ID.cigars`, `HS.cigars`, `other.cigars` and
#' `dp.cigars`. Reading a `region` needs the `tabix` command line tool.
#'
#' @param path Path to the table.
#' @param region A [GenomicRanges::GRanges] with a single interval to read,
#'   or `NULL` for the whole file.
#' @param quiet If `FALSE`, print the file name and number of lines read.
#' @return A [data.table::data.table] with the 7 columns above.
#' @family cigar filters
#' @keywords internal
#' @template ai-note
#' @export
#' @examples
#' if (nzchar(Sys.which("tabix"))) {
#'     path <- system.file("extdata", "legacy_tiny_sc_combined_4_files_cigars.tab.gz",
#'         package="scan2")
#'     region <- GenomicRanges::GRanges("22", IRanges::IRanges(30000000, 30200000))
#'     read_cigar_data(path, region=region)
#' }
read_cigar_data <- function(path, region, quiet=FALSE) {
    if (!quiet) cat('Importing CIGAR stats from', path, '\n')
    col.classes <- c('character', rep('integer', 6))
    read_tabix_data(path=path, region=region, quiet=quiet, colClasses=col.classes)
}

        
#' Add CIGAR operation counts to a SCAN2 object
#'
#' A step of the SCAN2 pipeline: joins the single cell and bulk CIGAR
#' operation counts to every site of the object's table and computes the
#' indel and clipping rates (see [compute_cigar_scores()]). Followed by
#' [compute_excess_cigar_scores()].
#'
#' The CIGAR filters test whether the single cell has more indel (I/D) or
#' clipping (H/S) CIGAR operations at a site than the matched bulk, a sign
#' of misalignment. A somatic SNV only adds mismatches (M operations), so
#' the bulk and single cell profiles should agree; a somatic indel adds an
#' I or D operation the bulk lacks, so the indel CIGAR filter is not well
#' suited to indels, though it is still applied.
#'
#' Only the object's `region` is read. Sites missing from a table get `NA`
#' counts. The object's table is changed by reference, so copies of the
#' object share the new columns.
#'
#' @param object A [SCAN2][SCAN2-class] object with its `gatk` table.
#' @param sc.cigars.path,bulk.cigars.path Paths to the single cell and bulk
#'   CIGAR count tables (see [read_cigar_data()]).
#' @param quiet If `FALSE`, report progress.
#' @return `object` with the count columns (`M.cigars`, `ID.cigars`,
#'   `HS.cigars`, `other.cigars`, `dp.cigars` and the same with suffix
#'   `.bulk`) and the rates added to its `gatk` table, and its `cigar.data`
#'   slot set to a data.frame of the number of sites read from each table and
#'   the two paths.
#' @family scan2 objects: building and pipeline steps
#' @template ai-note
#' @export
#' @examples
#' if (nzchar(Sys.which("tabix"))) {
#'     x <- example_scan2()
#'     f <- function(name) system.file("extdata", name, package="scan2")
#'     x <- add_cigar_data(x, f("legacy_tiny_sc_combined_4_files_cigars.tab.gz"),
#'         f("legacy_tiny_bulk_combined_4_files_cigars.tab.gz"), quiet=TRUE)
#'     x@cigar.data
#' }
setGeneric("add_cigar_data", function(object, sc.cigars.path, bulk.cigars.path, quiet=FALSE)
    standardGeneric("add_cigar_data"))
#' @rdname add_cigar_data
setMethod("add_cigar_data", "SCAN2", function(object, sc.cigars.path, bulk.cigars.path, quiet=FALSE) {
    check_slots(object, 'gatk')

    sc <- read_cigar_data(sc.cigars.path, region=object@region, quiet=quiet)
    bulk <- read_cigar_data(bulk.cigars.path, region=object@region, quiet=quiet)

    if (!quiet) cat('joining CIGAR data..\n')
    object@gatk[sc, on=c('chr', 'pos'),
        c('M.cigars', 'ID.cigars', 'HS.cigars', 'other.cigars', 'dp.cigars') :=
            list(i.M.cigars, i.ID.cigars, i.HS.cigars, i.other.cigars, i.dp.cigars)]
    object@gatk[bulk, on=c('chr', 'pos'),
        c('M.cigars.bulk', 'ID.cigars.bulk', 'HS.cigars.bulk', 'other.cigars.bulk', 'dp.cigars.bulk') :=
            list(i.M.cigars, i.ID.cigars, i.HS.cigars, i.other.cigars, i.dp.cigars)]

    if (!quiet) cat('computing CIGAR op rates..\n')
    compute_cigar_scores(object@gatk)  # modifies by reference
    object@cigar.data <- data.frame(sc.sites=nrow(sc), bulk.sites=nrow(bulk),
        sc.path=sc.cigars.path, bulk.path=bulk.cigars.path)
    object
})


#' Null sites for the CIGAR filters
#'
#' Returns the germline het sites against which [cigar_emp_score()]
#' compares candidate sites: either taken from the object, or read from a
#' table of null sites with precomputed scores. Used by
#' [compute_excess_cigar_scores()].
#'
#' Scoring is quadratic in the number of null sites, so by default
#' (`legacy=TRUE`) only the resampled training sites are used, as in the
#' original SCAN2; `legacy=FALSE` uses all training sites, which can be very
#' slow.
#'
#' @param object A [SCAN2][SCAN2-class] object on which [add_cigar_data()]
#'   has been run. Not used if `path` is given.
#' @param path Path to a table of null sites, read with
#'   [data.table::fread()]; `NULL` to take them from `object`.
#' @param legacy If `TRUE`, use only resampled training sites; otherwise
#'   all training sites.
#' @return A [data.table::data.table] of null sites. From `object`, the
#'   matching rows of its `gatk` table with rates added by
#'   [compute_cigar_scores()]; from `path`, the file's contents.
#' @family cigar filters
#' @keywords internal
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' nrow(cigar_get_null_sites(x))
#' nrow(cigar_get_null_sites(x, legacy=FALSE))
#' path <- system.file("extdata", "legacy_tiny_cigardata.tab.gz", package="scan2")
#' head(cigar_get_null_sites(path=path))
cigar_get_null_sites <- function(object, path=NULL, legacy=TRUE) {
    if (is.null(path)) {
        check_slots(object, c('gatk', 'cigar.data'))
        if (legacy) {
            null.sites <- object@gatk[resampled.training.site==TRUE]
        } else {
            null.sites <- object@gatk[training.site==TRUE]
        }
        compute_cigar_scores(null.sites)
    } else {
        # When read from disk, scores were already computed
        null.sites <- data.table::fread(path)
    }

    null.sites
}


#' Score sites for excess CIGAR operations
#'
#' A step of the SCAN2 pipeline, after [add_cigar_data()]: scores every site
#' for excess indel and clipping CIGAR operations in the single cell (see
#' [cigar_emp_score()]) and records the score cutoffs that the CIGAR filters
#' in [call_mutations()] use.
#'
#' For each mutation type the cutoffs are the `cg.id.q` and `cg.hs.q`
#' quantiles (from the configuration's
#' `*_cigar_id_score_quantile_cutoff` and `*_cigar_hs_score_quantile_cutoff`,
#' 0.05 in the tiny example) of the null sites' own scores. A site passes a
#' CIGAR filter if its score is at least the cutoff (greater than, in legacy
#' mode). The null sites' scores are those stored in `null.path`, which the
#' pipeline computes once for the whole genome. With `null.path=NULL`, they
#' are the `id.score` and `hs.score` columns already in the object's table,
#' so the cutoffs are `NA` if the scores have not been computed before.
#'
#' Scoring is slow, so scores computed earlier can be read from
#' `precomputed.path` instead; that table must list exactly the object's
#' sites, in the same order.
#'
#' @param object A [SCAN2][SCAN2-class] object on which [add_cigar_data()]
#'   has been run.
#' @param null.path Path to a table of null sites with precomputed scores,
#'   or `NULL` to use the object's own training sites (see
#'   [cigar_get_null_sites()]).
#' @param precomputed.path Path to a bgzipped, tabix-indexed table of
#'   precomputed `id.score` and `hs.score` for the object's sites, or `NULL`
#'   to compute them.
#' @param legacy If `TRUE`, match the original SCAN2 (see
#'   [cigar_emp_score()] and [cigar_get_null_sites()]).
#' @param quiet If `FALSE`, report progress and timings.
#' @return `object` with columns `id.score` and `hs.score` added to its
#'   `gatk` table (by reference), and its `excess.cigar.scores` slot set to a
#'   list with elements `snv` and `indel`, each a one-row data.frame of
#'   `sites`, `null.sites`, the cutoffs `id.score.q` and `hs.score.q`, and
#'   `legacy`. Stops if a precomputed table does not match the object's
#'   sites.
#' @family scan2 objects: building and pipeline steps
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' null.path <- system.file("extdata", "legacy_tiny_cigardata.tab.gz", package="scan2")
#' x <- compute_excess_cigar_scores(x, null.path=null.path, quiet=TRUE)
#' x@excess.cigar.scores
setGeneric("compute_excess_cigar_scores", function(object, null.path=NULL, precomputed.path=NULL, legacy=TRUE, quiet=FALSE)
    standardGeneric("compute_excess_cigar_scores"))
#' @rdname compute_excess_cigar_scores
setMethod("compute_excess_cigar_scores", "SCAN2", function(object, null.path=NULL, precomputed.path=NULL, legacy=TRUE, quiet=FALSE) {
    check_slots(object, c('gatk', 'static.filter.params', 'cigar.data'))
    null.sites <- cigar_get_null_sites(object, path=null.path, legacy=legacy)
    if (!quiet) {
        if (legacy) {
            cat(sprintf('LEGACY: computing CIGAR op rates only at resampled training sites (n=%d)..\n',
                nrow(null.sites)))
        } else {
            cat(sprintf('WARNING: using the full set of training het germline sites (n=%d) for CIGAR op calculations may be prohibitively slow\n',
                nrow(null.sites)))
        }
    }

    muttypes <- c('snv', 'indel')
    object@excess.cigar.scores <- setNames(lapply(muttypes, function(mt) {
        null.sites.mt <- null.sites[muttype == mt]
        test <- object@gatk[muttype == mt]
        if (is.null(precomputed.path)) {
            pc <- perfcheck("excess CIGAR ops (ID)",
                    id.scores <- cigar_emp_score(training=null.sites.mt, test=test,
                        which='id', quiet=quiet, legacy=legacy),
                report.mem=FALSE)
            pc <- perfcheck("excess CIGAR ops (HS)",
                    hs.scores <- cigar_emp_score(training=null.sites.mt, test=test,
                        which='hs', quiet=quiet, legacy=legacy),
                report.mem=FALSE)
            if (!quiet) cat(pc, '\n')
        } else {
            tab <- read_tabix_data(path=precomputed.path, region=object@region, quiet=quiet)
            tab <- tab[muttype == mt]
            id.scores <- tab$id.score
            hs.scores <- tab$hs.score
            # Extra sanity check to ensure read-in data is parallel to the gatk table
            if (nrow(tab) != nrow(test) || any(tab$chr != test$chr))
                stop('excess cigar score file ', precomputed.path, ' does not exactly match internal table chromosomes')
            if (nrow(tab) != nrow(test) || any(tab$pos != test$pos))
                stop('excess cigar score file ', precomputed.path, ' does not exactly match internal table positions')
            if (nrow(tab) != nrow(test) || any(tab$refnt != test$refnt))
                stop('excess cigar score file ', precomputed.path, ' does not exactly match internal table refnt')
            if (nrow(tab) != nrow(test) || any(tab$altnt != test$altnt))
                stop('excess cigar score file ', precomputed.path, ' does not exactly match internal table altnt')
        }
        object@gatk[muttype == mt, c('id.score', 'hs.score') := list(id.scores, hs.scores)]

        sfp <- object@static.filter.params[[mt]]
        data.frame(sites=nrow(object@gatk[muttype==mt]),
            null.sites=nrow(null.sites.mt),
            # These quantile calculations are identical for each chunk (because the set of
            # null sites is always the set over the whole genome). Recalculating doesn't
            # waste that much time.
            id.score.q=quantile(null.sites.mt$id.score, prob=sfp$cg.id.q, na.rm=TRUE),
            hs.score.q=quantile(null.sites.mt$hs.score, prob=sfp$cg.hs.q, na.rm=TRUE),
            legacy=legacy)
    }), muttypes)
    object
})
