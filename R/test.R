# Utility functions for comparing results. Each prints a one-line report and
# invisibly returns the result, so callers (test_output(), the testthat suite)
# can check it: list(test, nfail, detail). nfail is NA when the inputs have
# different lengths.
test_result <- function(msg, nfail, detail='')
    invisible(list(test=msg, nfail=nfail, detail=detail))

check_length <- function(a, b, msg) {
    ret <- length(a) != length(b)
    if (ret)
        cat(sprintf('test: %-30sFAILED equal input lengths (a=%d, b=%d)\n', msg, length(a), length(b)))
    return(ret)
}


test_equal <- function(a, b, msg, verbose=FALSE) {
    if (check_length(a, b, msg))
        return(test_result(msg, NA_integer_, sprintf('different lengths (a=%d, b=%d)', length(a), length(b))))
    nfail <- sum(xor(is.na(a), is.na(b)) | a != b, na.rm=TRUE)
    if (nfail > 0)
        cat(sprintf("test: %-30sFAILED equality (%d sites)\n", msg, nfail))
    else {
        if (verbose) cat(sprintf("test: %-30sPASS\n", msg))
        else cat('.')
    }
    test_result(msg, nfail)
}


test_tol <- function(a, b, msg, tolerance=1e-6, verbose=FALSE) {
    if (check_length(a, b, msg))
        return(test_result(msg, NA_integer_, sprintf('different lengths (a=%d, b=%d)', length(a), length(b))))
    nfail <- sum(xor(is.na(a), is.na(b)) | abs(a-b) > tolerance, na.rm=TRUE)
    detail <- ''
    if (nfail > 0) {
        cat(sprintf('test: %-30sFAILED equality w/tolerance=%g (%d sites)\n', msg, tolerance, nfail))
        w <- which(xor(is.na(a), is.na(b)) | abs(a - b) > 
            tolerance)
        cat('indexes: '); print(w)
        cat('abs(diffs): '); print(abs(a-b)[w])
        detail <- sprintf('tolerance=%g; indexes: %s; abs(diffs): %s', tolerance,
            paste(head(w, 20), collapse=' '), paste(signif(head(abs(a-b)[w], 20), 3), collapse=' '))
    } else {
        if (verbose) cat(sprintf("test: %-30sPASS\n", msg))
        else cat('.')
    }
    test_result(msg, nfail, detail)
}


# Prebuilt integrated tables are distributed for the standard test
# sets. Rebuilding is only necessary if the parsing code for combining
# and annotating GATK tables, phasing and cross-sample panels changes.
#
# The genome is always split into the chunks that a single worker would use,
# regardless of n.cores. AB estimates near chunk edges depend slightly on
# where the chunks start, and the default tiling changes with the number of
# workers, so a fixed tiling is needed for results to be identical at any
# n.cores.
#
# hg38_tiny (chr22:30-32 Mb, hg38) has no original SCAN-SNV calls, so
# test_output() cannot check it; it is tested against recorded baselines only
# (tests/testthat/test-baselines.R).
#
# report.mem - passed to perfcheck(). Each memory report runs gc() twice;
#       on the test data this more than doubles the runtime.

#' Run the SCAN2 pipeline on a shipped test data set
#'
#' Runs the full SCAN2 analysis of single cell `h25` on one of the test data
#' sets shipped with scan2 (or on a custom set) and returns the
#' [SCAN2][SCAN2-class] object. Use it to check an installation, or with
#' [test_output()] to compare the results with the original SCAN-SNV calls.
#'
#' The steps are those of the pipeline: optionally rebuild the integrated
#' table with [make_integrated_table()], then [make_scan()] and
#' [run_pipeline()] with the AB fits, CIGAR, depth, binned count and
#' sensitivity covariate files of the test set. The genome is always split
#' into the chunks one worker would use, whatever `n.cores` is, because AB
#' estimates near chunk edges depend slightly on where chunks start; this
#' keeps results identical at any number of cores.
#'
#' The test sets are:
#'
#' * `legacy_tiny`: 2 Mb of chromosome 22 (hs37d5) from the legacy test set.
#' * `legacy_chr22`: all of chromosome 22 (hs37d5).
#' * `hg38_tiny`: chr22:30-32 Mb on hg38. It has no original SCAN-SNV calls,
#'   so [test_output()] cannot check it; it is tested against recorded
#'   baselines only.
#' * `legacy_custom`: files given in `custom`.
#'
#' @param test.data Which test set to run, see Details.
#' @param verbose Not used.
#' @param custom For `test.data="legacy_custom"`: a list with `sc.sample`,
#'   the single cell to analyze, and `path`, the directory holding the input
#'   files (named like the shipped ones without the test set prefix, e.g.
#'   `mmq60.tab.gz`, `config.yaml`).
#' @param legacy If `TRUE`, use the test config as shipped, which sets
#'   `mimic_legacy: true` to reproduce the original SCAN-SNV pipeline. If
#'   `FALSE`, run the current (production) code path from a copy of the
#'   config with `mimic_legacy: false`, and use the prebuilt production
#'   integrated table.
#' @param n.cores Number of cores. If more than 1, sets
#'   `future::plan(future::multicore)` with that many workers; the plan is
#'   left in place afterwards.
#' @param rebuild.integrated.table If `TRUE`, build the integrated table
#'   from the raw GATK tables into a temporary file, which tests the table
#'   building code. If `FALSE`, use the prebuilt table shipped with the test
#'   set; this is faster, and only needs rebuilding when the parsing code
#'   changes.
#' @param report.mem Passed to [perfcheck()]: report memory use of each
#'   step. Each report runs [gc()] twice, which more than doubles the runtime
#'   on test data.
#' @return A [SCAN2][SCAN2-class] object with the attributes
#'   `testpipe.oldfiles`, `testpipe.legacy`, `testpipe.test.data` and
#'   `testpipe.custom`, which [test_output()] reads. An error if
#'   `test.data="legacy_custom"` and `custom` is `NULL`.
#' @seealso [example_scan2()], which caches the `legacy_tiny` result for
#'   examples.
#' @family testing
#' @template ai-note
#' @export
#' @examples
#' \dontrun{
#' # Takes about 40 s on one core (more with rebuild.integrated.table=TRUE)
#' x <- testpipe("legacy_tiny", n.cores=1)
#' test_output(x)
#' }
testpipe <- function(test.data=c('legacy_tiny', 'legacy_chr22', 'hg38_tiny', 'legacy_custom'), verbose=FALSE, custom=NULL, legacy=TRUE, n.cores=parallelly::availableCores(), rebuild.integrated.table=TRUE, report.mem=FALSE)
{
    if (n.cores > 1) {
        future::plan(future::multicore, workers=n.cores)
    }

    test.data <- match.arg(test.data)
    if (test.data == 'legacy_custom' && is.null(custom))
        stop('when test.data=legacy_custom, a list must be supplied to "custom"')

    # test parameters and files
    if (test.data != 'legacy_custom') {
        sc.sample <- 'h25'
        fpath <- function(...) system.file('extdata', paste0(test.data, '_', ...), package='scan2')
    } else {
        sc.sample <- custom$sc.sample
        fpath <- function(...) file.path(custom$path, paste0(...))
    }

    mmq60 <- fpath('mmq60.tab.gz')
    mmq1 <- fpath('mmq1.tab.gz')
    phased.vcf <- fpath('phase_info.tab.gz')
    panel <- fpath('cross_sample_panel.tab.gz')
    abfits <- fpath('fits.rda')
    sccigars <- fpath('sc_combined_4_files_cigars.tab.gz')
    bulkcigars <- fpath('bulk_combined_4_files_cigars.tab.gz')
    trainingcigars <- fpath('cigardata.tab.gz')
    dptab <- fpath('sc_dptab.rda')
    sc.binned.counts <- fpath('sc_binned_counts.tab.gz')
    bulk.binned.counts <- fpath('bulk_binned_counts.tab.gz')
    gc.content.bins <- fpath('gc_content_bins.tab.gz')
    abmodel.covs <- fpath('abmodel_covariates.tab.gz')
    depth.covs <- fpath('depth_covariates.tab.gz')
    config.yaml <- fpath('config.yaml')

    # The test configs set mimic_legacy: true. For legacy=FALSE, run the
    # production code path from a copy of the config with mimic_legacy: false,
    # and use the prebuilt production-mode integrated table (see
    # data-raw/legacy_test_data/build_production_integrated_table.R).
    prebuilt.int.tab <- fpath(if (legacy) 'integrated_table.tab.gz' else 'production_integrated_table.tab.gz')
    if (!legacy) {
        config <- yaml::read_yaml(config.yaml)
        config$mimic_legacy <- FALSE
        config.yaml <- tempfile(fileext='.yaml')
        yaml::write_yaml(config, config.yaml)
    }

    if (rebuild.integrated.table) {
        # This is a file to be written out. Would be nice to allow an already-created
        # table to be supplied to run_pipeline, but that would require special support
        # for chunked parallelization. Just take the easy path and write out a temp file.
        int.tab.path <- tempfile()
        int.tab.gz.path <- paste0(int.tab.path, '.gz')

        # A dummy object contains no actual single cell ID.  This is appropriate for
        # making the integrated table because the integrated table represents all
        # cells in an analysis.
        dummy.object <- make_scan(config.path=config.yaml)
        x <- make_integrated_table(dummy.object=dummy.object,
            mmq60.tab=mmq60, mmq1.tab=mmq1,
            phased.vcf=phased.vcf, panel=panel,
            grs.for.parallelization=analysis_set_tiling_for_parallelization(dummy.object, n.cores=1),
            report.mem=report.mem)
        write_integrated_table(inttab=x$gatk, out.tab=int.tab.path, out.tab.gz=int.tab.gz.path)
    } else {
        cat("Using prebuilt integrated table. Use rebuild.integrated.table=TRUE to test table integration code.\n")
        int.tab.gz.path <- prebuilt.int.tab
    }

    # Now a true object for a specific single cell is needed
    object <- make_scan(single.cell=sc.sample, config.path=config.yaml)
    ret <- run_pipeline(object=object,
        int.tab=int.tab.gz.path, abfits=abfits,
        sccigars=sccigars, bulkcigars=bulkcigars,
        trainingcigars=trainingcigars, dptab=dptab,
        sc.binned.counts=sc.binned.counts, bulk.binned.counts=bulk.binned.counts,
        gc.content.bins=gc.content.bins,
        abmodel.covs=abmodel.covs, depth.covs=depth.covs,
        grs.for.parallelization=analysis_set_tiling_for_parallelization(object, n.cores=1),
        report.mem=report.mem, verbose=FALSE)

    # Using old files (particularly CIGAR op count tables) allows comparison
    # of some columns that no longer make sense to compare.
    attr(ret, 'testpipe.oldfiles') <- TRUE
    attr(ret, 'testpipe.legacy') <- legacy
    attr(ret, 'testpipe.test.data') <- test.data
    attr(ret, 'testpipe.custom') <- custom

    ret
}


#' Compare test pipeline results with the original SCAN-SNV calls
#'
#' Checks the output of [testpipe()] against the somatic genotype tables of
#' the original (legacy) SCAN-SNV pipeline shipped with the test data, column
#' by column, and prints a report. Use it to confirm that a code change or a
#' new installation reproduces the legacy results.
#'
#' For SNVs and indels separately, both tables are restricted to comparable
#' sites. The legacy table keeps sites with bulk depth of at least 11, single
#' cell depth of at least 6 and no low-MAPQ alt reads in bulk. The new table
#' keeps sites that pass the SNV static filter cutoffs (bulk depth, single
#' cell depth and alt reads, dbSNP), with no alt reads in bulk, bulk genotype
#' `0/0`, no low-MAPQ alt reads in bulk and, for indels, presence in the
#' cross-sample panel. In legacy mode, sites not admitted to FDR prior
#' estimation are also not scored, so they cannot be compared. If the site
#' sets differ, an error line is printed and the comparison uses their
#' intersection.
#'
#' Exact equality is checked for positions, genotypes, depths and test
#' flags; a tolerance of `1e-6` is used for allele balance, p-values, FDRs
#' and CIGAR scores. `ab` is compared as `min(ab, 1-ab)` and `gp.mu` by
#' absolute value. For indels the cross-sample panel columns are also
#' compared. CIGAR counts and scores are compared only when `old.files` is
#' `TRUE`, because the current CIGAR counting (pysam) does not reproduce the
#' legacy counts (samtools) exactly.
#'
#' @param pipeline.output A [SCAN2][SCAN2-class] object from [testpipe()].
#' @param test.data,custom,legacy The test set, custom file list and mode
#'   used; read from the attributes [testpipe()] sets.
#' @param old.files If `TRUE`, also compare CIGAR counts and scores (valid
#'   only when the old CIGAR files were used, as [testpipe()] does).
#' @param verbose If `TRUE`, print a line for every passing check; otherwise
#'   a dot. Failures are always printed.
#' @return Invisibly, a data.frame with one row per check and columns
#'   `muttype`, `test` (the column checked), `nfail` (the number of differing
#'   sites; `NA` if the two inputs have different lengths) and `detail`. An
#'   error for `test.data="hg38_tiny"`, which has no legacy calls.
#' @family testing
#' @template ai-note
#' @export
#' @examples
#' \dontrun{
#' # Runs the test pipeline first: about 40 s
#' x <- testpipe("legacy_tiny", n.cores=1)
#' res <- test_output(x, verbose=FALSE)
#' res[!is.na(res$nfail) & res$nfail > 0, ]
#' }
test_output <- function(pipeline.output,
    test.data=attr(pipeline.output, 'testpipe.test.data'),
    custom=attr(pipeline.output, 'testpipe.custom'),
    legacy=attr(pipeline.output, 'testpipe.legacy'),
    old.files=attr(pipeline.output, 'testpipe.oldfiles'),
    verbose=TRUE)
{
    # Every check's result, invisibly returned as a data.frame with columns
    # muttype, test, nfail and detail.
    if (test.data == 'hg38_tiny')
        stop('hg38_tiny has no original SCAN-SNV calls to compare with; it is tested against recorded baselines')

    results <- list()
    for (mt in c('snv', 'indel')) {
        if (test.data != 'legacy_custom') {
            legacy.rda <-
                system.file('extdata', paste0(test.data, '_', mt, '_somatic_genotypes.rda'),
                    package='scan2')
        } else {
            legacy.rda <- file.path(custom$path, paste0(mt, '_somatic_genotypes.rda'))
        }

        l <- get(load(legacy.rda))
        cat('MUTTYPE =', mt, '-------------------------------------------\n')

        # necessary to look at a subset of the legacy output and pipeline
        # output. in the new pipeline's legacy mode, sites that are not admitted
        # for FDR prior estimation are *also* not scored for FDR. these sites are
        # are filtered out by both pipelines in the final calling due to static
        # filters so ignoring them will not affect validity. the sites can't be
        # compared due to missing FDR scores in the new pipeline.
        #
        # don't need to use the higher DP >= 10 cutoff for indels because that
        # was applied after processing, so the lower DP sites will be present.
        l <- l[l$bulk.dp >= 11 & (is.na(l$alt.1.lowmq) | l$alt.1.lowmq == 0) & l$dp >= 6,]
    
        # always use snv filters here: legacy code did not apply DP >= 10.
        # indels additionally differed from SNVs by panel sites (nalleles) and
        # the CIGAR test cutoff values (which isn't used to subset here).
        sfp <- pipeline.output@static.filter.params[['snv']]
        p <- pipeline.output@gatk[
                muttype == mt &
                # indel sites not in the panel (nalleles=0) were removed by merge() in legacy
                (muttype == 'snv' | nalleles > 0) &
                bulk.dp >= sfp$min.bulk.dp &
                (is.na(balt.lowmq) | balt.lowmq == 0) &
                balt == 0 & bulk.gt == '0/0' &
                (dbsnp == '.' | !sfp$exclude.dbsnp) &
                scalt >= sfp$min.sc.alt &
                dp >= sfp$min.sc.dp]

        l$id <- paste(l$chr, l$pos, l$refnt, l$altnt)
        p[, id := paste(chr, pos, refnt, altnt)]

        ul <- setdiff(l$id, p$id)
        up <- setdiff(p$id, l$id)
        if (length(ul) > 0 || length(up) > 0) {
            ub <- intersect(p$id, l$id)
            cat('ERROR: data frames contain different sites:', length(ub), 'shared, ', length(ul), 'unique to truth set,', length(up), 'unique to new results\n')
            cat('reducing to intersection\n')
            setkey(p, id)
            p <- p[ub,]
            rownames(l) <- l$id
            l <- l[ub,]
            rownames(l) <- NULL
        }

        mt.results <- list(
            test_equal(l$chr, p$chr, "chr", verbose=verbose),
            test_equal(l$pos, p$pos, "pos", verbose=verbose),
            test_equal(l$refnt, p$refnt, "refnt", verbose=verbose),
            test_equal(l$altnt, p$altnt, "altnt", verbose=verbose),
            test_equal(l$dbsnp, p$dbsnp, "dbsnp", verbose=verbose),
            test_equal(l$h25, p$h25, "h25", verbose=verbose),
            # used to be called hunamp, now unambiguously labeled as bulk.gt
            test_equal(l$hunamp, p$bulk.gt, "bulk.gt", verbose=verbose),
            test_equal(l$dp, p$dp, "dp", verbose=verbose),
            test_equal(l$af, p$af, "af", verbose=verbose),
            test_equal(l$bulk.dp, p$bulk.dp, "bulk.dp", verbose=verbose),
            test_tol(abs(l$gp.mu), abs(p$gp.mu), "gp.mu", verbose=verbose),
            test_tol(l$gp.sd, p$gp.sd, "gp.sd", verbose=verbose),
            test_tol(pmin(l$ab,1-l$ab), pmin(p$ab,1-p$ab), "ab", verbose=verbose),
            test_tol(l$abc.pv, p$abc.pv, "abc.pv", verbose=verbose),
            test_tol(l$lysis.pv, p$lysis.pv, "lysis.pv", verbose=verbose),
            test_tol(l$mda.pv, p$mda.pv, "mda.pv", verbose=verbose),
            test_tol(l$nt, p$nt, "nt", verbose=verbose),
            test_tol(l$na, p$na, "na", verbose=verbose),
            # the beta in the current SCAN2 table is not derived from the same min.
            # FDR method used in legacy. the old beta is computed internally when
            # calculating the final FDR estimates, but it is not saved in the table.
            #test_tol(l$lysis.beta, p$lysis.beta, "lysis.beta", verbose=verbose)
            test_tol(l$lysis.fdr, p$lysis.fdr, "lysis.fdr", verbose=verbose),
            #test_tol(l$mda.beta, p$mda.beta, "mda.beta", verbose=verbose)
            test_tol(l$mda.fdr, p$mda.fdr, "mda.fdr", verbose=verbose))
        # test cross sample panel values
        if (mt == 'indel') {
            mt.results <- c(mt.results, list(
                test_equal(l$nalleles, p$nalleles, 'panel: nalleles', verbose=verbose),
                test_equal(l$unique.donors, p$unique.donors, 'panel: unique.donors', verbose=verbose),
                test_equal(l$unique.cells, p$unique.cells, 'panel: unique.cells', verbose=verbose),
                test_equal(l$unique.bulks, p$unique.bulks, 'panel: unique.bulks', verbose=verbose),
                test_equal(l$max.out, p$max.out, 'panel: max.out', verbose=verbose),
                test_equal(l$sum.out, p$sum.out, 'panel: sum.out', verbose=verbose),
                test_equal(l$sum.bulk, p$sum.bulk, 'panel: sum.bulk', verbose=verbose)))
        }

        # CIGARs are necessarily different because the legacy script (which used
        # samtools view at every candidate site and was too slow for all-sites mode, verbose=verbose)
        # produces different CIGAR counts than the new script (which uses pysam).
        # the counts generally trend together very well, but they would have to be
        # exact for these tests to work out.
        if (!is.null(old.files)) {
            if (old.files) {
                mt.results <- c(mt.results, list(
                    test_tol(l$id.score.y, p$id.score.y, "id.score.y", verbose=verbose),
                    test_tol(l$id.score.x, p$id.score.x, "id.score.x", verbose=verbose),
                    test_tol(l$id.score, p$id.score, "id.score", verbose=verbose),
                    test_tol(l$hs.score.y, p$hs.score.y, "hs.score.y", verbose=verbose),
                    test_tol(l$hs.score.x, p$hs.score.x, "hs.score.x", verbose=verbose),
                    test_tol(l$hs.score, p$hs.score, "hs.score", verbose=verbose),
                    test_tol(l$cigar.id.test, p$cigar.id.test, "cigar.id.test", verbose=verbose),
                    test_tol(l$cigar.hs.test, p$cigar.hs.test, "cigar.hs.test", verbose=verbose),
                    test_equal(l$M.cigars, p$M.cigars, "M.cigars", verbose=verbose),
                    test_equal(l$ID.cigars, p$ID.cigars, "ID.cigars", verbose=verbose),
                    test_equal(l$HS.cigars, p$HS.cigars, "HS.cigars", verbose=verbose),
                    test_equal(l$other.cigars, p$other.cigars, "other.cigars", verbose=verbose),
                    test_equal(l$dp.cigars, p$dp.cigars, "dp.cigars", verbose=verbose),
                    test_equal(l$M.cigars.bulk, p$M.cigars.bulk, "M.cigars.bulk", verbose=verbose),
                    test_equal(l$ID.cigars.bulk, p$ID.cigars.bulk, "ID.cigars.bulk", verbose=verbose),
                    test_equal(l$HS.cigars.bulk, p$HS.cigars.bulk, "HS.cigars.bulk", verbose=verbose),
                    test_equal(l$other.cigars.bulk, p$other.cigars.bulk, "other.cigars.bulk", verbose=verbose),
                    test_equal(l$dp.cigars.bulk, p$dp.cigars.bulk, "dp.cigars.bulk", verbose=verbose)))
            }
        }
        mt.results <- c(mt.results, list(
            test_equal(l$lowmq.test, p$lowmq.test, "lowmq.test", verbose=verbose),
            test_equal(l$dp.test, p$dp.test, "dp.test", verbose=verbose)))
        cat('\n')
        results[[mt]] <- cbind(muttype=mt,
            do.call(rbind, lapply(mt.results, as.data.frame, stringsAsFactors=FALSE)))
    }

    invisible(do.call(rbind, unname(results)))
}


# Cache for example_scan2(): R CMD check runs all examples in one R session,
# so the ~40 s build happens once rather than once per help page.
.example_cache <- new.env(parent=emptyenv())

#' Small SCAN2 objects for examples
#'
#' Runs the full SCAN2 analysis on the tiny test data shipped with scan2
#' (2 Mb of chromosome 22 from the legacy test set, hs37d5) and returns the
#' result. Help page examples use it so that they run on real output.
#'
#' The first call takes about 40 seconds on one core; later calls in the same
#' R session return the cached objects. Console output and the warnings that
#' tiny data causes (e.g. mutation burdens that cannot be estimated reliably
#' from 2 Mb) are suppressed. The data are far too small for any scientific
#' use.
#'
#' @param summary If `TRUE`, return the [summary.SCAN2][summary.SCAN2-class]
#'   of the object instead of the object.
#' @return A [SCAN2][SCAN2-class] object, or its summary.
#' @seealso [testpipe()], which builds the same object and checks it.
#' @family testing
#' @template ai-note
#' @export
#' @examples
#' \donttest{
#' x <- example_scan2()
#' x
#' }
example_scan2 <- function(summary=FALSE) {
    if (is.null(.example_cache$object)) {
        utils::capture.output(
            .example_cache$object <- suppressWarnings(
                testpipe(test.data='legacy_tiny', legacy=FALSE, n.cores=1,
                    rebuild.integrated.table=FALSE)))
    }
    if (!summary)
        return(.example_cache$object)
    if (is.null(.example_cache$summary)) {
        utils::capture.output(
            .example_cache$summary <- suppressWarnings(summary(.example_cache$object)))
    }
    .example_cache$summary
}
