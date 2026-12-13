# Utility functions for comparing results. Each prints a one-line report and
# invisibly returns the result, so callers (test.output(), the testthat suite)
# can check it: list(test, nfail, detail). nfail is NA when the inputs have
# different lengths.
test.result <- function(msg, nfail, detail='')
    invisible(list(test=msg, nfail=nfail, detail=detail))

check.length <- function(a, b, msg) {
    ret <- length(a) != length(b)
    if (ret)
        cat(sprintf('test: %-30sFAILED equal input lengths (a=%d, b=%d)\n', msg, length(a), length(b)))
    return(ret)
}


test.equal <- function(a, b, msg, verbose=FALSE) {
    if (check.length(a, b, msg))
        return(test.result(msg, NA_integer_, sprintf('different lengths (a=%d, b=%d)', length(a), length(b))))
    nfail <- sum(xor(is.na(a), is.na(b)) | a != b, na.rm=TRUE)
    if (nfail > 0)
        cat(sprintf("test: %-30sFAILED equality (%d sites)\n", msg, nfail))
    else {
        if (verbose) cat(sprintf("test: %-30sPASS\n", msg))
        else cat('.')
    }
    test.result(msg, nfail)
}


test.tol <- function(a, b, msg, tolerance=1e-6, verbose=FALSE) {
    if (check.length(a, b, msg))
        return(test.result(msg, NA_integer_, sprintf('different lengths (a=%d, b=%d)', length(a), length(b))))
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
    test.result(msg, nfail, detail)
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
# report.mem - passed to perfcheck(). Each memory report runs gc() twice;
#       on the test data this more than doubles the runtime.
testpipe <- function(test.data=c('legacy_tiny', 'legacy_chr22', 'legacy_custom'), verbose=FALSE, custom=NULL, legacy=TRUE, n.cores=parallelly::availableCores(), rebuild.integrated.table=TRUE, report.mem=FALSE)
{
    if (n.cores > 1) {
        future::plan(future::multicore, workers=n.cores)
    }

    test.data <- match.arg(test.data)
    if (test.data == 'legacy_custom' & is.null(custom))
        stop('when test.data=legacy_custom, a list must be supplied to "custom"')

    # test parameters and files
    if (test.data != 'legacy_custom') {
        sc.sample <- 'h25'
        bulk.sample <- 'hunamp'
        tilewidth <- 1e6        # the legacy datasets are small
        fpath <- function(...) system.file('extdata', paste0(test.data, '_', ...), package='scan2')
    } else {
        sc.sample <- custom$sc.sample
        bulk.sample <- custom$bulk.sample
        tilewidth <- custom$tilewidth
        fpath <- function(...) paste0(custom$path, '/', ...)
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
    # production code path from a copy of the config with mimic_legacy: false.
    # The prebuilt integrated tables were made in legacy mode, so the table
    # must be rebuilt.
    if (!legacy) {
        if (!rebuild.integrated.table)
            stop('legacy=FALSE requires rebuild.integrated.table=TRUE: the prebuilt integrated tables were made in legacy mode')
        config <- yaml::read_yaml(config.yaml)
        config$mimic_legacy <- FALSE
        config.yaml <- tempfile(fileext='.yaml')
        yaml::write_yaml(config, config.yaml)
    }

    if (rebuild.integrated.table) {
        # This is a file to be written out. Would be nice to allow an already-created
        # table to be supplied to run.pipeline, but that would require special support
        # for chunked parallelization. Just take the easy path and write out a temp file.
        int.tab.path <- tempfile()
        int.tab.gz.path <- paste0(int.tab.path, '.gz')

        # A dummy object contains no actual single cell ID.  This is appropriate for
        # making the integrated table because the integrated table represents all
        # cells in an analysis.
        dummy.object <- make.scan(config.path=config.yaml)
        x <- make.integrated.table(dummy.object=dummy.object,
            mmq60.tab=mmq60, mmq1.tab=mmq1,
            phased.vcf=phased.vcf, panel=panel,
            grs.for.parallelization=analysis.set.tiling.for.parallelization(dummy.object, n.cores=1),
            report.mem=report.mem)
        write.integrated.table(inttab=x$gatk, out.tab=int.tab.path, out.tab.gz=int.tab.gz.path)
    } else {
        cat("Using prebuilt integrated table. Use rebuild.integrated.table=TRUE to test table integration code.\n")
        int.tab.gz.path <- fpath('integrated_table.tab.gz')
    }

    # Now a true object for a specific single cell is needed
    object <- make.scan(single.cell=sc.sample, config.path=config.yaml)
    ret <- run.pipeline(object=object,
        int.tab=int.tab.gz.path, abfits=abfits,
        sccigars=sccigars, bulkcigars=bulkcigars,
        trainingcigars=trainingcigars, dptab=dptab,
        sc.binned.counts=sc.binned.counts, bulk.binned.counts=bulk.binned.counts,
        gc.content.bins=gc.content.bins,
        abmodel.covs=abmodel.covs, depth.covs=depth.covs,
        grs.for.parallelization=analysis.set.tiling.for.parallelization(object, n.cores=1),
        report.mem=report.mem, verbose=FALSE)

    # Using old files (particularly CIGAR op count tables) allows comparison
    # of some columns that no longer make sense to compare.
    attr(ret, 'testpipe.oldfiles') <- TRUE
    attr(ret, 'testpipe.legacy') <- legacy
    attr(ret, 'testpipe.test.data') <- test.data
    attr(ret, 'testpipe.custom') <- custom

    ret
}


test.output <- function(pipeline.output,
    test.data=attr(pipeline.output, 'testpipe.test.data'),
    custom=attr(pipeline.output, 'testpipe.custom'),
    legacy=attr(pipeline.output, 'testpipe.legacy'),
    old.files=attr(pipeline.output, 'testpipe.oldfiles'),
    verbose=TRUE)
{
    # Every check's result, invisibly returned as a data.frame with columns
    # muttype, test, nfail and detail.
    results <- list()
    for (mt in c('snv', 'indel')) {
        if (test.data != 'legacy_custom') {
            legacy.rda <-
                system.file('extdata', paste0(test.data, '_', mt, '_somatic_genotypes.rda'),
                    package='scan2')
        } else {
            legacy.rda <- paste0(custom$path, '/', mt, '_somatic_genotypes.rda')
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
        if (length(ul) > 0 | length(up) > 0) {
            ub <- intersect(p$id, l$id)
            cat('ERROR: data frames contain different sites:', length(ub), 'shared, ', length(ul), 'unique to truth set,', length(up), 'unique to new results\n')
            cat('reducing to intersection\n')
            setkey(p, id)
            p <- p[ub,]
            rownames(l) <- l$id
            l <- l[ub,]
            rownames(l) <- NULL
        }

        results[[length(results)+1]] <- c(list(muttype=mt), test.equal(l$chr, p$chr, "chr", verbose=verbose))
        results[[length(results)+1]] <- c(list(muttype=mt), test.equal(l$pos, p$pos, "pos", verbose=verbose))
        results[[length(results)+1]] <- c(list(muttype=mt), test.equal(l$refnt, p$refnt, "refnt", verbose=verbose))
        results[[length(results)+1]] <- c(list(muttype=mt), test.equal(l$altnt, p$altnt, "altnt", verbose=verbose))
        results[[length(results)+1]] <- c(list(muttype=mt), test.equal(l$dbsnp, p$dbsnp, "dbsnp", verbose=verbose))
        results[[length(results)+1]] <- c(list(muttype=mt), test.equal(l$h25, p$h25, "h25", verbose=verbose))
        # used to be called hunamp, now unambiguously labeled as bulk.gt
        results[[length(results)+1]] <- c(list(muttype=mt), test.equal(l$hunamp, p$bulk.gt, "bulk.gt", verbose=verbose))
        results[[length(results)+1]] <- c(list(muttype=mt), test.equal(l$dp, p$dp, "dp", verbose=verbose))
        results[[length(results)+1]] <- c(list(muttype=mt), test.equal(l$af, p$af, "af", verbose=verbose))
        results[[length(results)+1]] <- c(list(muttype=mt), test.equal(l$bulk.dp, p$bulk.dp, "bulk.dp", verbose=verbose))
        results[[length(results)+1]] <- c(list(muttype=mt), test.tol(abs(l$gp.mu), abs(p$gp.mu), "gp.mu", verbose=verbose))
        results[[length(results)+1]] <- c(list(muttype=mt), test.tol(l$gp.sd, p$gp.sd, "gp.sd", verbose=verbose))
        results[[length(results)+1]] <- c(list(muttype=mt), test.tol(pmin(l$ab,1-l$ab), pmin(p$ab,1-p$ab), "ab", verbose=verbose))
        results[[length(results)+1]] <- c(list(muttype=mt), test.tol(l$abc.pv, p$abc.pv, "abc.pv", verbose=verbose))
        results[[length(results)+1]] <- c(list(muttype=mt), test.tol(l$lysis.pv, p$lysis.pv, "lysis.pv", verbose=verbose))
        results[[length(results)+1]] <- c(list(muttype=mt), test.tol(l$mda.pv, p$mda.pv, "mda.pv", verbose=verbose))
        results[[length(results)+1]] <- c(list(muttype=mt), test.tol(l$nt, p$nt, "nt", verbose=verbose))
        results[[length(results)+1]] <- c(list(muttype=mt), test.tol(l$na, p$na, "na", verbose=verbose))
        # the beta in the current SCAN2 table is not derived from the same min.
        # FDR method used in legacy. the old beta is computed internally when
        # calculating the final FDR estimates, but it is not saved in the table.
        #test.tol(l$lysis.beta, p$lysis.beta, "lysis.beta", verbose=verbose)
        results[[length(results)+1]] <- c(list(muttype=mt), test.tol(l$lysis.fdr, p$lysis.fdr, "lysis.fdr", verbose=verbose))
        #test.tol(l$mda.beta, p$mda.beta, "mda.beta", verbose=verbose)
        results[[length(results)+1]] <- c(list(muttype=mt), test.tol(l$mda.fdr, p$mda.fdr, "mda.fdr", verbose=verbose))
        # test cross sample panel values
        if (mt == 'indel') {
            results[[length(results)+1]] <- c(list(muttype=mt), test.equal(l$nalleles, p$nalleles, 'panel: nalleles', verbose=verbose))
            results[[length(results)+1]] <- c(list(muttype=mt), test.equal(l$unique.donors, p$unique.donors, 'panel: unique.donors', verbose=verbose))
            results[[length(results)+1]] <- c(list(muttype=mt), test.equal(l$unique.cells, p$unique.cells, 'panel: unique.cells', verbose=verbose))
            results[[length(results)+1]] <- c(list(muttype=mt), test.equal(l$unique.bulks, p$unique.bulks, 'panel: unique.bulks', verbose=verbose))
            results[[length(results)+1]] <- c(list(muttype=mt), test.equal(l$max.out, p$max.out, 'panel: max.out', verbose=verbose))
            results[[length(results)+1]] <- c(list(muttype=mt), test.equal(l$sum.out, p$sum.out, 'panel: sum.out', verbose=verbose))
            results[[length(results)+1]] <- c(list(muttype=mt), test.equal(l$sum.bulk, p$sum.bulk, 'panel: sum.bulk', verbose=verbose))
        }

        # CIGARs are necessarily different because the legacy script (which used
        # samtools view at every candidate site and was too slow for all-sites mode, verbose=verbose)
        # produces different CIGAR counts than the new script (which uses pysam).
        # the counts generally trend together very well, but they would have to be
        # exact for these tests to work out.
        if (!is.null(old.files)) {
            if (old.files) {
                results[[length(results)+1]] <- c(list(muttype=mt), test.tol(l$id.score.y, p$id.score.y, "id.score.y", verbose=verbose))
                results[[length(results)+1]] <- c(list(muttype=mt), test.tol(l$id.score.x, p$id.score.x, "id.score.x", verbose=verbose))
                results[[length(results)+1]] <- c(list(muttype=mt), test.tol(l$id.score, p$id.score, "id.score", verbose=verbose))
                results[[length(results)+1]] <- c(list(muttype=mt), test.tol(l$hs.score.y, p$hs.score.y, "hs.score.y", verbose=verbose))
                results[[length(results)+1]] <- c(list(muttype=mt), test.tol(l$hs.score.x, p$hs.score.x, "hs.score.x", verbose=verbose))
                results[[length(results)+1]] <- c(list(muttype=mt), test.tol(l$hs.score, p$hs.score, "hs.score", verbose=verbose))
                results[[length(results)+1]] <- c(list(muttype=mt), test.tol(l$cigar.id.test, p$cigar.id.test, "cigar.id.test", verbose=verbose))
                results[[length(results)+1]] <- c(list(muttype=mt), test.tol(l$cigar.hs.test, p$cigar.hs.test, "cigar.hs.test", verbose=verbose))
                results[[length(results)+1]] <- c(list(muttype=mt), test.equal(l$M.cigars, p$M.cigars, "M.cigars", verbose=verbose))
                results[[length(results)+1]] <- c(list(muttype=mt), test.equal(l$ID.cigars, p$ID.cigars, "ID.cigars", verbose=verbose))
                results[[length(results)+1]] <- c(list(muttype=mt), test.equal(l$HS.cigars, p$HS.cigars, "HS.cigars", verbose=verbose))
                results[[length(results)+1]] <- c(list(muttype=mt), test.equal(l$other.cigars, p$other.cigars, "other.cigars", verbose=verbose))
                results[[length(results)+1]] <- c(list(muttype=mt), test.equal(l$dp.cigars, p$dp.cigars, "dp.cigars", verbose=verbose))
                results[[length(results)+1]] <- c(list(muttype=mt), test.equal(l$M.cigars.bulk, p$M.cigars.bulk, "M.cigars.bulk", verbose=verbose))
                results[[length(results)+1]] <- c(list(muttype=mt), test.equal(l$ID.cigars.bulk, p$ID.cigars.bulk, "ID.cigars.bulk", verbose=verbose))
                results[[length(results)+1]] <- c(list(muttype=mt), test.equal(l$HS.cigars.bulk, p$HS.cigars.bulk, "HS.cigars.bulk", verbose=verbose))
                results[[length(results)+1]] <- c(list(muttype=mt), test.equal(l$other.cigars.bulk, p$other.cigars.bulk, "other.cigars.bulk", verbose=verbose))
                results[[length(results)+1]] <- c(list(muttype=mt), test.equal(l$dp.cigars.bulk, p$dp.cigars.bulk, "dp.cigars.bulk", verbose=verbose))
            }
        }
        results[[length(results)+1]] <- c(list(muttype=mt), test.equal(l$lowmq.test, p$lowmq.test, "lowmq.test", verbose=verbose))
        results[[length(results)+1]] <- c(list(muttype=mt), test.equal(l$dp.test, p$dp.test, "dp.test", verbose=verbose))
        cat('\n')
    }

    invisible(do.call(rbind, lapply(results, as.data.frame, stringsAsFactors=FALSE)))
}
