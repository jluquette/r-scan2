#' Time an expression and report memory use
#'
#' Evaluates `expr` and returns a one-line report of its CPU and elapsed
#' time and, optionally, R's memory use. The pipeline functions use it to
#' log each step of each chunk.
#'
#' CPU time is user plus system time, including child processes. With
#' `report.mem=TRUE`, [gc()] is run before timing and afterwards (`full=TRUE,
#' reset=TRUE`) to read the memory in use and the peak since the last reset.
#' Each [gc()] takes 1-2 s: unnoticeable on whole genomes but most of the
#' runtime on small test data.
#'
#' @param msg Label for the step.
#' @param expr Expression to evaluate, in the caller's environment, so
#'   assignments inside it are visible afterwards.
#' @param print.header If `TRUE`, return only the column header line;
#'   `msg` and `expr` are ignored and nothing is evaluated.
#' @param report.mem If `TRUE`, report memory use in Mb; otherwise `NA`.
#' @return A character string: step label, memory used (Mb), peak memory
#'   (Mb), CPU time (s) and elapsed time (s). With `print.header=TRUE`, the
#'   header line.
#' @family pipeline entry points
#' @template ai-note
#' @keywords internal
#' @export
#' @examples
#' perfcheck(print.header=TRUE)
#' perfcheck("sum", s <- sum(as.numeric(1:1e6)), report.mem=FALSE)
#' s
perfcheck <- function(msg, expr, print.header=FALSE, report.mem=TRUE) {
    if (print.header) {
        return(sprintf('%45s | %7s %10s %7s %7s',  # add +1 for decimal, +1 for 1 place after decimal
            'Step (chunk)', 'Mem Mb', 'Peak Mb', 'Time(s)', 'Elapsed'))
    }
    t <- system.time(eval(expr), gcFirst=report.mem)
    mem.used <- NA
    max.mem.used <- NA
    if (report.mem) {
        g <- gc(full=TRUE, reset=TRUE)
        mem.used <- sum(g[,which(colnames(g)=='used')+1])
        max.mem.used <- sum(g[,which(colnames(g)=='max used')+1])
    }
    sprintf('%40s |  %5.1f %8.1f %5.1f %5.1f', msg,
        mem.used, max.mem.used,
        # combine user, system, and child cpu time
        sum(t[names(t) != 'elapsed']),
        t['elapsed'])
}

#' Restrict matrix operations to one thread
#'
#' Sets the BLAS and OpenMP thread counts to 1 until the calling function
#' exits. SCAN2 parallelizes over genome chunks, so multithreaded matrix
#' operations inside a chunk only compete for cores; one thread also keeps
#' floating point results independent of the number of cores.
#'
#' `RhpcBLASctl::blas_set_num_threads(1)` alone does not work for OpenMP
#' builds of OpenBLAS (e.g. conda-forge's `openblas=*=openmp*`), so the
#' OpenMP thread count is also set to 1. The OpenMP setting is restored when
#' the calling function exits (via [on.exit()] in `envir`), so other OpenMP
#' users such as data.table are not left single-threaded. The setting
#' applies to the current process only: future workers do not inherit it,
#' so call it at the start of every worker function too.
#'
#' @param envir Environment of the function whose exit restores the OpenMP
#'   thread count; by default the caller.
#' @param quiet If `FALSE`, print a message.
#' @return Invisibly, the OpenMP thread count before the call.
#' @family pipeline entry points
#' @template ai-note
#' @keywords internal
#' @export
#' @examples
#' f <- function() {
#'     single_thread_blas(quiet=TRUE)
#'     RhpcBLASctl::omp_get_max_threads()   # 1 inside f()
#' }
#' f()
#' RhpcBLASctl::omp_get_max_threads()       # restored
single_thread_blas <- function(envir=parent.frame(), quiet=FALSE) {
    # N.B. only affects the current process, and future workers do not inherit
    # it: plan(multisession) workers are separate R processes, and LLVM's OpenMP
    # runtime reinitializes after fork() in plan(multicore) workers. Call this at
    # the start of every future_lapply() worker function as well.
    if (!quiet)
        cat('Setting BLAS and OpenMP thread counts to 1. This prevents multithreaded matrix multiplication in chunks where it is undesired.\n')
    old.omp.threads <- RhpcBLASctl::omp_get_max_threads()
    RhpcBLASctl::blas_set_num_threads(1)
    RhpcBLASctl::omp_set_num_threads(1)
    do.call(on.exit,
        list(substitute(RhpcBLASctl::omp_set_num_threads(n), list(n=old.omp.threads)), add=TRUE),
        envir=envir)
    invisible(old.omp.threads)
}

# Threads for scan2's compiled code: option scan2.threads if it is set, else
# the number of workers in the caller's future plan, so that callers that
# parallelized with future workers keep their parallelism; at least 1.
scan2_threads <- function() {
    n <- getOption('scan2.threads')
    if (is.null(n)) {
        n <- future::nbrOfWorkers()
        if (!is.finite(n))
            n <- 1L
    }
    max(1L, as.integer(n))
}

#' @rdname run_pipeline
#' @export
run_chunked_pipeline <- function(object, int.tab, abfits,
    sccigars, bulkcigars, trainingcigars,
    ab.ests.and.models.path=NULL,
    excess.cigar.scores.path=NULL,
    what.to.compute=c("ab.ests.and.models", "excess.cigar"),
    grs.for.parallelization=analysis_set_tiling_for_parallelization(object),
    report.mem=TRUE, verbose=TRUE)
{
    # what.to.compute - somewhat of a misnomer: the list of things to either compute
    #       or add to the object. If either of the *.path arguments are supplied,
    #       the values are not "computed" here but rather read from file. IMPORTANT:
    #       if any component of what.to.compute is left out, then it will be neither
    #       computed OR read in from file - there will be no columns associated with
    #       that component in the final table.
    what.to.compute <- match.arg(what.to.compute, several.ok=TRUE)

    cat('Starting SCAN2 pipeline on', length(grs.for.parallelization), 'tiles\n')
    cat('Will compute:', what.to.compute, '\n')
    single_thread_blas()
    # Callers that parallelized the tiles with future workers get as many
    # threads instead, unless they set scan2.threads.
    withr::local_options(scan2.threads=scan2_threads())
    cat('Using', getOption('scan2.threads'), 'threads\n')
    tiles <- grs.for.parallelization

    # The tile-by-tile version of this function ran the tiles with
    # future_lapply(future.seed=0), which advances this process's random
    # numbers by two draws, whatever the tiles, their number or the future
    # plan (future.apply 1.20.0, future 1.67.0). Later steps of run_pipeline()
    # use random numbers, so the same two draws are made here to keep their
    # results.
    if (length(tiles) > 0) {
        invisible(sample.int(n=1L, size=1L))
        invisible(sample.int(n=1L, size=1L))
    }

    # One object holds the sites of every tile; each step runs once on it.
    # Results are those of one object per tile joined with concat(): every
    # step but the AB estimates works site by site, and compute_ab_estimates()
    # gives each tile's sites the training hSNPs the tile's own object read.
    x <- make_scan(config=object@config, single.cell=object@single.cell, region=tiles,
        pipeline.version=object@pipeline.version['version'],
        pipeline.buildnum=object@pipeline.version['buildnum'],
        pipeline.githash=object@pipeline.version['githash'])

    pc <- perfcheck('read_integrated_table',
        x <- read_integrated_table(x, path=int.tab, quiet=!verbose),
        report.mem=report.mem)
    cat(pc, '\n')
    # The table comes keyed, so sorted by chromosome name; put the rows in
    # tile order, as concat() joined the tiles. The sort is stable, so each
    # tile keeps its own key order. Precomputed files are read tile by tile
    # in the same order.
    tile.of.site <- GenomicRanges::findOverlaps(
        GenomicRanges::GRanges(x@gatk$chr, IRanges::IRanges(x@gatk$pos, width=1)),
        tiles, select='first')
    x@gatk[, .tile := tile.of.site]
    data.table::setorderv(x@gatk, '.tile')
    x@gatk[, .tile := NULL]
    data.table::setindex(x@gatk, resampled.training.site)
    data.table::setindex(x@gatk, muttype)

    if ('ab.ests.and.models' %in% what.to.compute) {
        pc <- perfcheck('add_ab_fits',
            x <- add_ab_fits(x, path=abfits), report.mem=report.mem)
        cat(pc, '\n')

        pc <- perfcheck(paste0('compute_ab_estimates', ifelse(!is.null(ab.ests.and.models.path), ' (precomputed)', '')),
            x <- compute_ab_estimates(x, path=ab.ests.and.models.path, quiet=!verbose, tiles=tiles),
            report.mem=report.mem)
        cat(pc, '\n')

        pc <- perfcheck(paste0('compute_models', ifelse(!is.null(ab.ests.and.models.path), ' (precomputed)', '')),
            x <- compute_models(x, path=ab.ests.and.models.path, verbose=verbose),
            report.mem=report.mem)
        cat(pc, '\n')
    }

    if ('excess.cigar' %in% what.to.compute) {
        pc <- perfcheck('add_cigar_data',
            x <- add_cigar_data(x, sccigars, bulkcigars, quiet=!verbose),
            report.mem=report.mem)
        cat(pc, '\n')

        # The 'legacy' mode for compute_excess_cigar_scores isn't actually legacy, it
        # is still the default method. Legacy uses only resampled germline hets for
        # the null CIGAR distn while the new mode uses all germline hets.
        pc <- perfcheck(paste0('compute_excess_cigar_scores', ifelse(!is.null(excess.cigar.scores.path), ' (precomputed)', '')),
            x <- compute_excess_cigar_scores(object=x, null.path=trainingcigars,
                precomputed.path=excess.cigar.scores.path, legacy=TRUE, quiet=!verbose),
            report.mem=report.mem)
        cat(pc, '\n')
    }
    cat("Per-tile steps complete.\n")

    # The object as concat() made it from the tiles' objects: the same slots,
    # and @gatk without a key or indices. concat() of this one object would
    # do the same but copy @gatk.
    gatk <- x@gatk
    x@gatk <- gatk[0]
    pc <- perfcheck('finishing the object', {
        x <- concat(x)
        data.table::setkey(gatk, NULL)
        data.table::setindex(gatk, NULL)
        x@gatk <- gatk
    }, report.mem=report.mem)
    cat(pc, '\n')
    x
}


#' Run the SCAN2 analysis of one single cell
#'
#' Runs every step of the SCAN2 analysis of a single cell on the integrated
#' table and the precomputed inputs, and returns the analyzed
#' [SCAN2][SCAN2-class] object with mutation calls, burden and sensitivity.
#' This is the main step of the SCAN2 pipeline (`call_mutations.R`);
#' [testpipe()] runs it on test data.
#'
#' `run_chunked_pipeline()` does the per-site steps on the sites of the
#' tiles in `grs.for.parallelization`: it makes one SCAN2 object holding
#' every tile's sites, reads the integrated table ([read_integrated_table()])
#' and, depending on `what.to.compute`, computes AB estimates and mutation
#' models ([add_ab_fits()], [compute_ab_estimates()], [compute_models()]) and
#' excess CIGAR scores ([add_cigar_data()], [compute_excess_cigar_scores()]).
#' Results are identical to running one object per tile and joining them
#' with [concat()], as earlier versions did: each tile's sites get AB
#' estimates from the training hSNPs near that tile only. The work is
#' parallelized with threads, not with `future` workers: option
#' `scan2.threads` if set, else as many threads as the current [future::plan()]
#' has workers. If a precomputed path is given, that part is read from file
#' instead of computed. A component left
#' out of `what.to.compute` is neither computed nor read, so its columns are
#' missing.
#'
#' `run_pipeline()` runs `run_chunked_pipeline()` with both components, then
#' on the whole object: [compute_static_filters()],
#' [compute_fdr_prior_data()], [compute_fdr()], [call_mutations()] at the
#' config's `target_fdr`, [add_depth_profile()], [add_binned_counts()],
#' [compute_mutburden()], [add_sensitivity_covariates()] and
#' [compute_sensitivity_models()]. If the config sets `mimic_legacy`, the
#' steps use legacy mode and the random number generator is set back to
#' Mersenne-Twister after the parallel step, to reproduce very old SCAN2
#' results. Each step's time and memory are printed with [perfcheck()].
#'
#' @param object A [SCAN2][SCAN2-class] object for one single cell, from
#'   [make_scan()].
#' @param int.tab Path to the tabix-indexed integrated table, from
#'   [make_integrated_table()] and [write_integrated_table()].
#' @param abfits Path to the AB model parameter fits (`.rda`) of the cell.
#' @param sccigars,bulkcigars Paths to the CIGAR operation count tables of
#'   the single cell and the bulk at candidate sites.
#' @param trainingcigars Path to the CIGAR counts at germline training sites,
#'   the null distribution for excess CIGAR scores.
#' @param dptab Path to the depth profile (`.rda`) from
#'   [digest_depth_profile()].
#' @param sc.binned.counts,bulk.binned.counts,gc.content.bins Paths to the
#'   binned read counts of the cell and the bulk and the GC content of the
#'   bins (see [read_binned_counts()]).
#' @param ab.ests.and.models.path Optional path to a tabix-indexed file of
#'   precomputed AB estimates and mutation models, read instead of computed.
#' @param excess.cigar.scores.path Optional path to a tabix-indexed file of
#'   precomputed excess CIGAR scores.
#' @param abmodel.covs,depth.covs Paths to the AB model and depth covariate
#'   tables of the sensitivity windows (see [add_sensitivity_covariates()]).
#' @param what.to.compute Which per-chunk parts to compute or read:
#'   `"ab.ests.and.models"` and/or `"excess.cigar"`.
#' @param grs.for.parallelization [GenomicRanges::GRanges] of non-overlapping
#'   tiles, with sequence lengths: the sites analyzed, and the ranges that
#'   decide which training hSNPs each site's AB estimate uses.
#' @param report.mem Passed to [perfcheck()].
#' @param verbose If `TRUE`, print the messages of each step.
#' @return The analyzed [SCAN2][SCAN2-class] object. `run_chunked_pipeline()`
#'   returns the object after the per-chunk steps only.
#' @family pipeline entry points
#' @template ai-note
#' @export
#' @examples
#' \dontrun{
#' # Takes about 40 s; testpipe() runs the same on any shipped test set
#' f <- function(name) system.file("extdata", paste0("legacy_tiny_", name), package="scan2")
#' x <- make_scan(single.cell="h25", config.path=f("config.yaml"))
#' x <- run_pipeline(x, int.tab=f("integrated_table.tab.gz"), abfits=f("fits.rda"),
#'     sccigars=f("sc_combined_4_files_cigars.tab.gz"),
#'     bulkcigars=f("bulk_combined_4_files_cigars.tab.gz"),
#'     trainingcigars=f("cigardata.tab.gz"), dptab=f("sc_dptab.rda"),
#'     sc.binned.counts=f("sc_binned_counts.tab.gz"),
#'     bulk.binned.counts=f("bulk_binned_counts.tab.gz"),
#'     gc.content.bins=f("gc_content_bins.tab.gz"),
#'     abmodel.covs=f("abmodel_covariates.tab.gz"),
#'     depth.covs=f("depth_covariates.tab.gz"),
#'     grs.for.parallelization=analysis_set_tiling_for_parallelization(x, n.cores=1))
#' }
run_pipeline <- function(object, int.tab, abfits, sccigars, bulkcigars, trainingcigars, dptab,
    sc.binned.counts, bulk.binned.counts, gc.content.bins,
    ab.ests.and.models.path=NULL,
    excess.cigar.scores.path=NULL,
    abmodel.covs,
    depth.covs,
    grs.for.parallelization=analysis_set_tiling_for_parallelization(object),
    report.mem=TRUE, verbose=TRUE)
{
    cat('Starting chunked SCAN2 pipeline on', length(grs.for.parallelization), 'chunks\n')
    single_thread_blas()

    mimic_legacy <- object@config$mimic_legacy
    mode <- 'new'
    if (mimic_legacy) {
        cat("mimic_legacy=TRUE: trying to reproduce very old pipeline behavior.\n")
        mode <- 'legacy'
    }

    # Nothing in the chunked pipeline depends on legacy mode - yet
    x <- run_chunked_pipeline(object=object, int.tab=int.tab, abfits=abfits,
        sccigars=sccigars, bulkcigars=bulkcigars, trainingcigars=trainingcigars,
        ab.ests.and.models.path=ab.ests.and.models.path,
        excess.cigar.scores.path=excess.cigar.scores.path,
        what.to.compute=c("ab.ests.and.models", "excess.cigar"),
        grs.for.parallelization=grs.for.parallelization,
        report.mem=report.mem, verbose=verbose)

    # Old versions of future left R's RNG set to L'Ecuyer-CMRG after the
    # future_lapply(future.seed=...) that run_chunked_pipeline() used to run.
    # To reproduce results of older SCAN2 packages, reset to R's default
    # Mersenne-Twister (a no-op when the RNG is already Mersenne-Twister).
    if (mimic_legacy) {
        orng <- RNGkind()
        RNGkind('Mersenne-Twister')
    }

    pc <- perfcheck('compute_static_filters',
        x <- compute_static_filters(object=x, mode=mode), report.mem=report.mem)
    cat(pc, '\n')

    pc <- perfcheck('compute_fdr_prior_data',
        x <- compute_fdr_prior_data(x, mode=mode, quiet=!verbose),
        report.mem=report.mem)
    cat(pc, '\n')

    pc <- perfcheck('compute_fdr',
        x <- compute_fdr(x, mode=mode, quiet=!verbose),
        report.mem=report.mem)
    cat(pc, '\n')

    pc <- perfcheck('call_mutations',
        x <- call_mutations(x, target.fdr=object@config$target_fdr, quiet=!verbose),
        report.mem=report.mem)
    cat(pc, '\n')

    pc <- perfcheck('add_depth_profile',
        x <- add_depth_profile(x, depth.path=dptab),
        report.mem=report.mem)
    cat(pc, '\n')

    pc <- perfcheck('add_binned_counts',
        x <- add_binned_counts(x, sc.path=sc.binned.counts, bulk.path=bulk.binned.counts, gc.path=gc.content.bins),
        report.mem=report.mem)
    cat(pc, '\n')

    pc <- perfcheck('compute_mutburden',
        x <- compute_mutburden(x),
        report.mem=report.mem)
    cat(pc, '\n')

    pc <- perfcheck('add_sensitivity_covariates',
        x <- add_sensitivity_covariates(x, abmodel.covs.path=abmodel.covs, depth.covs.path=depth.covs),
        report.mem=report.mem)
    cat(pc, '\n')

    pc <- perfcheck('compute_sensitivity_models',
        x <- compute_sensitivity_models(x),
        report.mem=report.mem)
    cat(pc, '\n')
    x
}



#' Build the integrated table of all cells of an individual
#'
#' Combines the GATK genotyping tables of all single cells and the bulk with
#' phasing, low mapping quality counts and the cross-sample panel into one
#' annotated table of every site, and marks somatic candidates and germline
#' training sites. This is the SCAN2 pipeline's table integration step
#' (`integrate_tables.R`); the table is shared by the analyses of all cells.
#'
#' The high mapping quality GATK table is read over the tiles of
#' `grs.for.parallelization`, in tile order, and annotated with per-sample
#' counts, mutation type and signature channel, low mapping quality alt
#' reads in bulk, phasing, the cross-sample panel and somatic candidate
#' status (using the static filter parameters in `dummy.object`). All tiles
#' are annotated at once; the table is the one that annotating each tile
#' and joining them gives. Germline training sites are then resampled (see
#' `gatk_resample_training_sites()`). The signature channels are read
#' from the high mapping quality table's `mutsig` column (see
#' [annotate_gatk()]).
#'
#' With `mimic_legacy` set in the config, legacy annotation is used and the
#' random number generator is reset to Mersenne-Twister. Legacy resampling
#' was done one chromosome at a time, so the resampled training sites, and
#' scores that depend on them like CIGAR scores, only match the old pipeline
#' for a single-chromosome run.
#'
#' @param dummy.object A [SCAN2][SCAN2-class] object with the configuration
#'   loaded but no single cell, from `make_scan(config.path=...)`. The
#'   integrated table covers all cells, so a cell-specific object makes no
#'   sense; but the sex must be right, since 1|1 phased genotypes on haploid
#'   sex chromosomes are informative for training sites.
#' @param mmq60.tab,mmq1.tab Paths to the tabix-indexed GATK tables of all
#'   samples at minimum mapping quality 60 and 1. Their site columns are
#'   `chr`, `pos`, `dbsnp`, `refnt`, `altnt` and `mutsig`, the mutation
#'   signature channel from the bcftools +mutsigs plugin.
#' @param phased.vcf Path to the tabix-indexed phasing table of germline
#'   SNPs.
#' @param panel Optional path to the tabix-indexed cross-sample panel.
#' @param grs.for.parallelization [GenomicRanges::GRanges] of
#'   non-overlapping tiles: the sites read, and their order in the table.
#' @param quiet If `FALSE`, print messages from file reading.
#' @param report.mem Passed to [perfcheck()].
#' @return A list: `gatk`, the integrated [data.table::data.table] (write it
#'   with [write_integrated_table()]), and `resampling.details`. An error if
#'   there are no somatic candidates, e.g. because the bulk is too closely
#'   related to the single cells.
#' @family pipeline entry points
#' @template ai-note
#' @export
#' @examples
#' \dontrun{
#' # Takes a few minutes
#' f <- function(name) system.file("extdata", paste0("legacy_tiny_", name), package="scan2")
#' dummy <- make_scan(config.path=f("config.yaml"))
#' it <- make_integrated_table(dummy, mmq60.tab=f("mmq60.tab.gz"), mmq1.tab=f("mmq1.tab.gz"),
#'     phased.vcf=f("phase_info.tab.gz"), panel=f("cross_sample_panel.tab.gz"),
#'     grs.for.parallelization=analysis_set_tiling_for_parallelization(dummy, n.cores=1))
#' out <- tempfile()
#' write_integrated_table(inttab=it$gatk, out.tab=out, out.tab.gz=paste0(out, ".gz"))
#' }
make_integrated_table <- function(dummy.object, mmq60.tab, mmq1.tab, phased.vcf, panel=NULL,
    grs.for.parallelization=analysis_set_tiling_for_parallelization(dummy.object),
    quiet=TRUE, report.mem=FALSE)
{
    # `dummy.object` - A SCAN2 object with a configuration file already loaded
    #       and parsed.  Note that it doesn't make sense to have a real object
    #       here because the integrated table represents all cells from an
    #       individual while a SCAN2 object is meant to represent only one
    #       single cell.
    #       The dummy.object, however, MUST have the correct sex so that
    #       training sites can be selected (this only affects haploid sex
    #       chromosomes, where 1|1 phased genotypes are informative)
    tiles <- grs.for.parallelization
    cat('Starting integrated table pipeline on', length(tiles), 'tiles.\n')

    mimic_legacy <- dummy.object@config$mimic_legacy
    if (mimic_legacy) {
        cat("mimic_legacy=TRUE: trying to reproduce very old pipeline behavior.\n")
        cat("mimic_legacy: WARNING: legacy resampled training sites (called hsnp_spikeins in legacy) will only be reproduced exactly if this pipeline is run on a single chromosome. Legacy resampling was performed one chromosome at a time; modern SCAN2 does not support this (and there is no reason to do so).\n")
        cat("mimic_legacy: WARNING: As a result, scores that rely on training site distributions (like CIGAR scores) will not match.\n")
    }

    # All tiles are read and annotated at once. Every annotation is per site
    # and each file is read in tile order, so the table is the one the
    # per-tile version (make_integrated_table_r()) built and joined.
    pc <- perfcheck('read and annotate raw data', {
        gatk <- read_tabix_data(path=mmq60.tab, region=tiles, quiet=quiet,
            # force chromosome column to be type=str and position column to be type=int
            # for chrom, forces e.g., 22 -> "22" so that non-numerical (e.g., X/Y)
            # chroms can be added.
            # for position, refnt, altnt, avoids the default logi type when nrow=0.
            # these columns are often used in joins and if they are the wrong type,
            # the joins will fail (even though you might think a 0 row join would
            # short circuit).
            colClasses=list(character=c('chr', 'refnt', 'altnt'), integer='pos'))

        # Columns in GATK are split as site data | sample-specific count data/genotypes
        # There are 6 site data columns (chr, pos, dbsnp ID, ref allele, alt allele,
        # mutation signature channel). Keep the columns split by site-wide data |
        # sample-specific data.
        if (ncol(gatk) < 6 || colnames(gatk)[6] != 'mutsig')
            stop(sprintf("column 6 of %s must be mutsig: annotate the GATK sites with the bcftools +mutsigs plugin", mmq60.tab))
        sitewide <- gatk[,1:6]
        samplespecific <- gatk[,-(1:6)]
        rm(gatk)

        annotate_gatk_counts(gatk.meta=sitewide, gatk=samplespecific,
            bulk.sample=dummy.object@bulk, sc.samples=names(dummy.object@config$sc_bams),
            legacy=mimic_legacy, quiet=quiet)
        annotate_gatk(gatk=sitewide)
        annotate_gatk_lowmq(sitewide, path=mmq1.tab, bulk=dummy.object@bulk, region=tiles, quiet=quiet)
        annotate_gatk_phasing(sitewide, phasing.path=phased.vcf, region=tiles, quiet=quiet,
            haploid.chroms=haploid_chroms(dummy.object))
        annotate_gatk_panel(sitewide, panel.path=panel, region=tiles, quiet=quiet)
        snv.sfp <- dummy.object@static.filter.params$snv
        indel.sfp <- dummy.object@static.filter.params$indel
        annotate_gatk_candidate_loci(sitewide,
            snv.min.bulk.dp=snv.sfp$min.bulk.dp,
            snv.max.bulk.alt=snv.sfp$max.bulk.alt,
            snv.max.bulk.af=snv.sfp$max.bulk.af,
            snv.max.bulk.binom.prob=snv.sfp$max.bulk.binom.prob,
            indel.min.bulk.dp=indel.sfp$min.bulk.dp,
            indel.max.bulk.alt=indel.sfp$max.bulk.alt,
            indel.max.bulk.af=indel.sfp$max.bulk.af,
            indel.max.bulk.binom.prob=indel.sfp$max.bulk.binom.prob,
            mode=ifelse(mimic_legacy, 'legacy', 'new'))

        # annotate_gatk() sorted the site columns by chromosome name, then
        # position and alleles; the sample columns are still in read order.
        # Each tile held one chromosome's sites, sorted the same way, so put
        # the chromosomes back in tile order (a stable reorder) to pair the
        # columns row for row as the tiles did. Bug list: the sort itself
        # misaligns the columns where one position's rows are not already in
        # allele order.
        tile.chroms <- unique(as.character(GenomeInfoDb::seqnames(tiles)))
        sitewide[, .chrom.rank := match(chr, tile.chroms)]
        data.table::setorderv(sitewide, '.chrom.rank')
        sitewide[, .chrom.rank := NULL]
        data.table::setkey(sitewide, NULL)   # the joined tiles had no key or indices
        data.table::setindex(sitewide, NULL)

        gatk <- cbind(sitewide, samplespecific)
        rm(sitewide, samplespecific)
    }, report.mem=report.mem)
    cat(pc, '\n')

    # Must happen after combining across chunks. Individual chunks may have 0
    # candidates.
    if (nrow(gatk[somatic.candidate == TRUE]) == 0)
        stop('0 somatic candidates detected. SCAN2 requires somatic candidates to have 0 supporting reads in the matched bulk - perhaps your bulk is too closely related to your single cells?')

    # future_lapply(future.seed=0) in the per-tile version advanced the
    # caller's random numbers by two draws whatever the tiles or plan (future
    # 1.67.0, future.apply 1.20.0); make the same draws.
    invisible(sample.int(n=1L, size=1L))
    invisible(sample.int(n=1L, size=1L))

    # Older versions of future left R's RNG as L'Ecuyer-CMRG after a
    # future.seed apply. To maintain compatibility with older SCAN2 packages,
    # reset to the R default Mersenne-Twister.
    if (mimic_legacy) {
        orng <- RNGkind()
        cat("Reverting RNG method from", orng[1], "to Mersenne-Twister for backward compatibility\n")
        RNGkind('Mersenne-Twister')
    }

    # This is only true because we only support human and mouse
    resampling.details <- gatk_resample_training_sites(gatk)
    list(gatk=gatk, resampling.details=resampling.details)
}


# The per-tile implementation that make_integrated_table() replaces: one
# table per tile in future workers, joined with rbindlist(). Kept for the
# tests that compare the two.
make_integrated_table_r <- function(dummy.object, mmq60.tab, mmq1.tab, phased.vcf, panel=NULL,
    grs.for.parallelization=analysis_set_tiling_for_parallelization(dummy.object),
    quiet=TRUE, report.mem=FALSE)
{
    # `dummy.object` - A SCAN2 object with a configuration file already loaded
    #       and parsed.  Note that it doesn't make sense to have a real object
    #       here because the integrated table represents all cells from an
    #       individual while a SCAN2 object is meant to represent only one
    #       single cell.
    #       The dummy.object, however, MUST have the correct sex so that
    #       training sites can be selected (this only affects haploid sex
    #       chromosomes, where 1|1 phased genotypes are informative)
    cat('Starting integrated table pipeline on', length(grs.for.parallelization), 'chunks.\n')

    mimic_legacy <- dummy.object@config$mimic_legacy
    if (mimic_legacy) {
        cat("mimic_legacy=TRUE: trying to reproduce very old pipeline behavior.\n")
        cat("mimic_legacy: WARNING: legacy resampled training sites (called hsnp_spikeins in legacy) will only be reproduced exactly if this pipeline is run on a single chromosome. Legacy resampling was performed one chromosome at a time; modern SCAN2 does not support this (and there is no reason to do so).\n")
        cat("mimic_legacy: WARNING: As a result, scores that rely on training site distributions (like CIGAR scores) will not match.\n")
    }

    progressr::with_progress({
        p <- progressr::progressor(along=seq_along(grs.for.parallelization))
        p(amount=0, class='sticky', perfcheck(print.header=TRUE))
        xs <- future.apply::future_lapply(seq_along(grs.for.parallelization), function(i) {
            single_thread_blas(quiet=TRUE)  # forked/multisession workers do not inherit the limit
            gr <- grs.for.parallelization[i,]

            pc <- perfcheck(paste('read and annotate raw data',i), {
                gatk <- read_tabix_data(path=mmq60.tab, region=gr, quiet=quiet,
                    # force chromosome column to be type=str and position column to be type=int
                    # for chrom, forces e.g., 22 -> "22" so that non-numerical (e.g., X/Y)
                    # chroms can be added.
                    # for position, refnt, altnt, avoids the default logi type when nrow=0.
                    # these columns are often used in joins and if they are the wrong type,
                    # the joins will fail (even though you might think a 0 row join would
                    # short circuit).
                    colClasses=list(character=c('chr', 'refnt', 'altnt'), integer='pos'))

                # Columns in GATK are split as site data | sample-specific count data/genotypes
                # There are 6 site data columns (chr, pos, dbsnp ID, ref allele, alt allele,
                # mutation signature channel). Keep the columns split by site-wide data |
                # sample-specific data.
                if (ncol(gatk) < 6 || colnames(gatk)[6] != 'mutsig')
                    stop(sprintf("column 6 of %s must be mutsig: annotate the GATK sites with the bcftools +mutsigs plugin", mmq60.tab))
                sitewide <- gatk[,1:6]
                samplespecific <- gatk[,-(1:6)]

                annotate_gatk_counts(gatk.meta=sitewide, gatk=samplespecific,
                    bulk.sample=dummy.object@bulk, sc.samples=names(dummy.object@config$sc_bams),
                    legacy=mimic_legacy, quiet=quiet)
                #p(amount=0, class='sticky', paste('counts', i))
                annotate_gatk(gatk=sitewide)
                #p(amount=0, class='sticky', paste('mutsigs', i))
                annotate_gatk_lowmq(sitewide, path=mmq1.tab, bulk=dummy.object@bulk, region=gr, quiet=quiet)
                #p(amount=0, class='sticky', paste('lowmq', i))
                annotate_gatk_phasing(sitewide, phasing.path=phased.vcf, region=gr, quiet=quiet,
                    haploid.chroms=haploid_chroms(dummy.object))
                #p(amount=0, class='sticky', paste('phase info', i))
                annotate_gatk_panel(sitewide, panel.path=panel, region=gr, quiet=quiet)
                #p(amount=0, class='sticky', paste('panel', i))
                snv.sfp <- dummy.object@static.filter.params$snv
                indel.sfp <- dummy.object@static.filter.params$indel
                annotate_gatk_candidate_loci(sitewide,
                    snv.min.bulk.dp=snv.sfp$min.bulk.dp,
                    snv.max.bulk.alt=snv.sfp$max.bulk.alt,
                    snv.max.bulk.af=snv.sfp$max.bulk.af,
                    snv.max.bulk.binom.prob=snv.sfp$max.bulk.binom.prob,
                    indel.min.bulk.dp=indel.sfp$min.bulk.dp,
                    indel.max.bulk.alt=indel.sfp$max.bulk.alt,
                    indel.max.bulk.af=indel.sfp$max.bulk.af,
                    indel.max.bulk.binom.prob=indel.sfp$max.bulk.binom.prob,
                    mode=ifelse(mimic_legacy, 'legacy', 'new'))
                #p(amount=0, class='sticky', paste('candidate loci', i))
            }, report.mem=report.mem)
            p(class='sticky', amount=1, pc)

            cbind(sitewide, samplespecific)
        }, future.seed=0)
    })

    gatk <- rbindlist(xs)

    # Must happen after combining across chunks. Individual chunks may have 0
    # candidates.
    if (nrow(gatk[somatic.candidate == TRUE]) == 0)
        stop('0 somatic candidates detected. SCAN2 requires somatic candidates to have 0 supporting reads in the matched bulk - perhaps your bulk is too closely related to your single cells?')

    # The above future_apply with future.seed changed R's RNG implementation
    # to L'Ecuyer-CMRG.  To maintain compatibility with older SCAN2 packages,
    # need to reset to the R default Mersenne-Twister
    if (mimic_legacy) {
        orng <- RNGkind()
        cat("Reverting RNG method from", orng[1], "to Mersenne-Twister for backward compatibility\n")
        RNGkind('Mersenne-Twister')
    }

    # This is only true because we only support human and mouse
    resampling.details <- gatk_resample_training_sites(gatk)
    list(gatk=gatk, resampling.details=resampling.details)
}



#' Join bulk-called sites to a VCF of pre-phased SNPs
#'
#' Keeps the SNPs of a pre-phased VCF that were also called in the bulk.
#' This is an alternative to population phasing with SHAPEIT or Eagle when
#' phase is known in advance, e.g. strain-specific SNPs of crossbred mice
#' (as in Luquette et al. 2022) or phase from long reads. Used by the SCAN2
#' pipeline step `join_phased_hsnps.R`.
#'
#' Sites are matched on chromosome, position, ID, reference and alternate
#' allele. The work is done in chunks so that a large VCF such as dbSNP (tens
#' of GB) is never read whole; chunks with no bulk sites skip reading the
#' phased VCF.
#'
#' @param dummy.object A [SCAN2][SCAN2-class] object with the configuration
#'   loaded; only used for the default chunks.
#' @param bulk.called.vcf Path to the tabix-indexed VCF of all sites called
#'   in bulk.
#' @param hsnps.vcf Path to the tabix-indexed VCF of phased SNPs, with a
#'   single phased genotype column.
#' @param grs.for.parallelization [GenomicRanges::GRanges] of chunks for
#'   parallel processing.
#' @param quiet If `FALSE`, print messages from file reading.
#' @param report.mem Passed to [perfcheck()].
#' @return A [data.table::data.table] of the phased SNPs called in bulk,
#'   with VCF columns `chr`, `pos`, `dbsnp`, `refnt`, `altnt`, `qual`,
#'   `filter`, `info`, `format` (`qual`, `filter` and `info` set to `"."`,
#'   `format` to `"GT"`) and `phasedgt`.
#' @family pipeline entry points
#' @template ai-note
#' @keywords internal
#' @export
#' @examples
#' \dontrun{
#' # Needs the bulk VCF and a phased SNP VCF, not shipped with scan2
#' dummy <- make_scan(config.path="config.yaml")
#' phased <- join_phased_hsnps(dummy, bulk.called.vcf="bulk_called.vcf.gz",
#'     hsnps.vcf="phased_hsnps.vcf.gz")
#' }
join_phased_hsnps <- function(dummy.object, bulk.called.vcf, hsnps.vcf,
    grs.for.parallelization=analysis_set_tiling_for_parallelization(dummy.object),
    quiet=TRUE, report.mem=FALSE)
{
    # It'd be nice not to do this in R.
    #
    #       2. Phasing by other datatypes.  There are several types of data that can
    #          phase variants (even at long range).  For example, long reads from
    #          PacBio can provide direct linkage over 10s of kilobases; different
    #          library prep for short read sequencing (long fragments); in some cell
    #          lines, single copy whole-chromosome losses have been induced and thus
    #          perfect phasing can be achieved for those chromosomes; etc.
    cat('Starting phased hSNP joining on', length(grs.for.parallelization), 'chunks.\n')

    progressr::with_progress({
        p <- progressr::progressor(along=seq_along(grs.for.parallelization))
        p(amount=0, class='sticky', perfcheck(print.header=TRUE))
        xs <- future.apply::future_lapply(seq_along(grs.for.parallelization), function(i) {
            single_thread_blas(quiet=TRUE)  # forked/multisession workers do not inherit the limit
            gr <- grs.for.parallelization[i,]

            pc <- perfcheck(paste('read vcfs and join',i), {
                # the per-sample genotype information is not relevant - we're just annotating
                # biallelic sites that are called (i.e., not no-called, which is genotype=./.
                # in GATK parlance) in bulk.
                gatk.dt <- read_tabix_data(path=bulk.called.vcf, region=gr, quiet=quiet)[,1:9]
                colnames(gatk.dt)[1:9] <- c('chr', 'pos', 'dbsnp', 'refnt', 'altnt', 'qual', 'filter', 'info', 'format')

                # Don't waste time reading in dbSNP if there are no GATK rows to annotate
                if (nrow(gatk.dt) == 0) {
                    # add empty final phased genotype column just to preserve table structure
                    gatk.dt[, phasedgt := NA]
                } else {
                    hsnps.dt <- read_tabix_data(path=hsnps.vcf, region=gr, quiet=quiet,
                        header='chr\tpos\tdbsnp\trefnt\taltnt\tqual\tfilter\tinfo\tformat\tphasedgt',
                        colClasses=list(character=c('refnt', 'altnt', 'qual', 'filter', 'info')))
                    hsnps.dt[, qual := '.']
                    hsnps.dt[, filter := '.']
                    hsnps.dt[, info := '.']
                    hsnps.dt[, format := 'GT']

                    # has the (required) side-effect of coercing all column types to character.
                    # in particular, when a file has 0 rows of data, data.table::fread will default
                    # all column types to logical, then it will complain if one tries to join to
                    # a non-logical type.
                    gatk.dt[, id := paste(chr, pos, dbsnp, refnt, altnt)]
                    hsnps.dt[, id := paste(chr, pos, dbsnp, refnt, altnt)]

                    # don't use setkey() here because it can reorder the data
                    gatk.dt <- merge(hsnps.dt, gatk.dt[, .(id)], by='id', all=FALSE, sort=FALSE)
                    gatk.dt$id <- NULL # no longer needed
                }
            }, report.mem=report.mem)
            p(class='sticky', amount=1, pc)

            gatk.dt
        })
    })

    gatk <- rbindlist(xs)
    gatk
}



#' Joint depth distribution of a single cell and the bulk
#'
#' Tabulates how many genome positions have each combination of single cell
#' and bulk sequencing depth. SCAN2 uses this depth profile to estimate the
#' fraction of the genome where calling is possible. Used by the SCAN2
#' pipeline step `digest_depth.R`; [add_depth_profile()] reads the saved
#' result.
#'
#' The per-position depths of both samples are read from the joint depth
#' matrix of all samples in one streaming pass over the tiles, in compiled
#' code that holds no part of the matrix in memory, with depths above
#' `clamp.dp` set to `clamp.dp`; the tables are those that summing
#' `digest_depth_2sample()` over the tiles gives. Decompression uses
#' `scan2.threads` threads (else as many as the [future::plan()] has
#' workers). Autosomes are summed into
#' one table; each sex chromosome gets its own table, so that, e.g., the
#' near-zero chrY depth of a female does not distort the autosomal profile.
#'
#' @param object A [SCAN2][SCAN2-class] object for one single cell.
#' @param matrix.path Path to the tabix-indexed joint depth matrix of all
#'   samples.
#' @param clamp.dp Depths above this are counted as `clamp.dp`.
#' @param grs.for.parallelization [GenomicRanges::GRanges] of tiles: the
#'   positions counted.
#' @param quiet Unused; kept for compatibility.
#' @param report.mem Passed to [perfcheck()].
#' @return A list: `dptab`, a `(clamp.dp+1) x (clamp.dp+1)` table of
#'   autosomal position counts by single cell depth (rows) and bulk depth
#'   (columns), all zero if no autosomes are analyzed; `dptabs.sex`, a list
#'   of such tables named by sex chromosome (empty if none are analyzed);
#'   and `clamp.dp`.
#' @family pipeline entry points
#' @template ai-note
#' @keywords internal
#' @export
#' @examples
#' \dontrun{
#' # Needs the joint depth matrix made by the pipeline
#' x <- make_scan(single.cell="h25", config.path="config.yaml")
#' dp <- digest_depth_profile(x, matrix.path="joint_depth_matrix.tab.gz")
#' with(dp, save(dptab, dptabs.sex, clamp.dp, file="depth_profile.rda"))
#' }
digest_depth_profile <- function(object, matrix.path, clamp.dp=500,
    grs.for.parallelization=analysis_set_tiling_for_parallelization(object),
    quiet=TRUE, report.mem=TRUE)
{
    cat('Digesting depth profile over', length(grs.for.parallelization), 'tiles.\n')
    tiles <- grs.for.parallelization
    autosomes <- genome_string_to_chroms(object@genome.string, group='auto')
    sex.chroms <- genome_string_to_chroms(object@genome.string, group='sex')

    # the 1-based columns of the two samples, as read_depth_2sample() finds them
    tf <- Rsamtools::TabixFile(matrix.path)
    open(tf)
    header <- read_tabix_header(tf)
    close(tf)
    col.strings <- strsplit(header, '\t')[[1]]
    for (s in c(object@single.cell, object@bulk))
        if (!(s %in% col.strings))
            stop(paste(ifelse(s == object@single.cell, 'single cell', 'bulk'), 'sample', s, 'not found in table'))
    sc.col <- which(col.strings == object@single.cell)
    bulk.col <- which(col.strings == object@bulk)

    # One streaming pass over the tiles of a chromosome group: the sum of
    # the tiles' digest_depth_2sample() tables, as the same table object.
    count <- function(group.tiles) {
        regions <- sprintf('%s:%d-%d', as.character(GenomeInfoDb::seqnames(group.tiles)),
            GenomicRanges::start(group.tiles), GenomicRanges::end(group.tiles))
        m <- .Call(C_depth_table_regions, matrix.path, regions, as.integer(sc.col),
            as.integer(bulk.col), as.integer(clamp.dp), as.integer(scan2_threads()),
            PACKAGE="scan2")
        lv <- as.character(0:clamp.dp)
        dimnames(m) <- setNames(list(lv, lv), c(object@single.cell, object@bulk))
        class(m) <- 'table'
        m
    }

    cat("Profiling autosomes..\n")
    auto.tiles <- tiles[as.character(GenomeInfoDb::seqnames(tiles)) %in% autosomes]
    if (length(auto.tiles) > 0) {
        pc <- perfcheck('digest autosomes', dptab.autosomes <- count(auto.tiles), report.mem=report.mem)
        cat(pc, '\n')
    } else {
        dptab.autosomes <- matrix(0, nrow=clamp.dp+1, ncol=clamp.dp+1)
    }

    cat("Profiling sex chromosomes..\n")
    dptabs.sex <- list()
    for (chrom in sex.chroms) {
        sex.tiles <- tiles[as.character(GenomeInfoDb::seqnames(tiles)) == chrom]
        if (length(sex.tiles) > 0) {
            pc <- perfcheck(paste('digest', chrom), dptabs.sex[[chrom]] <- count(sex.tiles), report.mem=report.mem)
            cat(pc, '\n')
        }
    }

    list(dptab=dptab.autosomes, dptabs.sex=dptabs.sex, clamp.dp=clamp.dp)
}


# The R implementation that digest_depth_profile() replaces: one
# digest_depth_2sample() per tile in future workers, tables summed. Kept for
# tests that check the compiled count against it.
digest_depth_profile_r <- function(object, matrix.path, clamp.dp=500,
    grs.for.parallelization=analysis_set_tiling_for_parallelization(object),
    quiet=TRUE, report.mem=TRUE)
{
    cat('Digesting depth profile using', length(grs.for.parallelization), 'chunks.\n')

    autosomes <- genome_string_to_chroms(object@genome.string, group='auto')
    sex.chroms <- genome_string_to_chroms(object@genome.string, group='sex')

    cat("Profiling autosomes..\n")
    auto.parallel <- grs.for.parallelization[as.character(GenomeInfoDb::seqnames(grs.for.parallelization)) %in% autosomes]
    # Might not be any autosomes in the analysis set
    if (length(auto.parallel) > 0) {
        progressr::with_progress({
            p <- progressr::progressor(along=seq_along(auto.parallel))
            p(amount=0, class='sticky', perfcheck(print.header=TRUE))
            xs <- future.apply::future_lapply(seq_along(auto.parallel), function(i) {
                single_thread_blas(quiet=TRUE)  # forked/multisession workers do not inherit the limit
                gr <- auto.parallel[i,]
                pc <- perfcheck(paste('digest_depth_2sample',i),
                    dptab <- digest_depth_2sample(path=matrix.path, sc.sample=object@single.cell,
                        bulk.sample=object@bulk, clamp.dp=clamp.dp, region=gr, quiet=quiet),
                    report.mem=report.mem)
                p(class='sticky', amount=1, pc)
    
                dptab
            })
        }, enable=TRUE)

        # Sum all of the tables
        dptab.autosomes <- Reduce(`+`, xs)
    } else {
        dptab.autosomes <- matrix(0, nrow=clamp.dp+1, ncol=clamp.dp+1)
    }

    cat("Profiling sex chromosomes..\n")
    # dptabs.sex is (as the plural name implies) a list of depth tables, one
    # for each sex chromosome. the chromosome names are the table keys. If no
    # sex chromosomes are in the analysis set, length=0 list.
    dptabs.sex <- list()
    # Do these one at a time and save the tables separately. E.g., for female
    # humans, don't want to add a bunch of near-0 depth chrY measurements.
    for (chrom in sex.chroms) {
        sex.parallel <- grs.for.parallelization[as.character(GenomeInfoDb::seqnames(grs.for.parallelization)) == chrom]
        if (length(sex.parallel) > 0) {
            progressr::with_progress({
                p <- progressr::progressor(along=seq_along(sex.parallel))
                p(amount=0, class='sticky', perfcheck(print.header=TRUE))
                xs <- future.apply::future_lapply(seq_along(sex.parallel), function(i) {
                    single_thread_blas(quiet=TRUE)  # forked/multisession workers do not inherit the limit
                    gr <- sex.parallel[i,]
                    pc <- perfcheck(paste('digest_depth_2sample',i),
                        dptab <- digest_depth_2sample(path=matrix.path, sc.sample=object@single.cell,
                            bulk.sample=object@bulk, clamp.dp=clamp.dp, region=gr, quiet=quiet),
                        report.mem=report.mem)
                    p(class='sticky', amount=1, pc)
    
                    dptab
                })
            }, enable=TRUE)
    
            # Sum all of the tables
            dptabs.sex[[chrom]] <- Reduce(`+`, xs)
        }
    }

    list(dptab=dptab.autosomes, dptabs.sex=dptabs.sex, clamp.dp=clamp.dp)
}



#' Callable regions of a single cell
#'
#' Finds the regions where both the single cell and the bulk have enough
#' depth for calling, from the joint depth matrix. Used by the SCAN2
#' pipeline step `make_callable_regions_bed.R`, which writes them as a BED
#' file for permutations.
#'
#' Positions with single cell depth of at least `min.sc.dp` and bulk depth
#' of at least `min.bulk.dp` are merged into ranges, tile by tile, as
#' [compute_callable_region()] does for one tile: a run of callable
#' positions that crosses a tile boundary gives one range on each side. Both
#' minimums are the object's static filter parameters for `muttype` (config
#' keys `snv_min_sc_dp`, `snv_min_bulk_dp` and the `indel_` equivalents).
#' The matrix is streamed in compiled code, holding none of it in memory,
#' with the tiles shared among `scan2.threads` threads (else as many as the
#' [future::plan()] has workers); the result does not depend on the number.
#'
#' @param object A [SCAN2][SCAN2-class] object for one single cell.
#' @param matrix.path Path to the tabix-indexed joint depth matrix of all
#'   samples.
#' @param muttype `"snv"` or `"indel"`.
#' @param grs.for.parallelization [GenomicRanges::GRanges] of
#'   non-overlapping tiles, in order: the positions considered, and where
#'   runs are split.
#' @param quiet Unused; kept for compatibility.
#' @param report.mem Passed to [perfcheck()].
#' @return A list: `regions` (a [GenomicRanges::GRanges] of callable
#'   regions), `sc.sample`, `bulk.sample`, `min.sc.dp` and `min.bulk.dp`.
#' @family pipeline entry points
#' @template ai-note
#' @keywords internal
#' @export
#' @examples
#' \dontrun{
#' # Needs the joint depth matrix made by the pipeline
#' x <- make_scan(single.cell="h25", config.path="config.yaml")
#' cr <- make_callable_regions(x, matrix.path="joint_depth_matrix.tab.gz", muttype="snv")
#' }
make_callable_regions <- function(object, matrix.path, muttype=c('snv', 'indel'),
    grs.for.parallelization=analysis_set_tiling_for_parallelization(object),
    quiet=TRUE, report.mem=TRUE)
{
    muttype <- match.arg(muttype)
    min.sc.dp <- object@static.filter.params[[muttype]]$min.sc.dp
    min.bulk.dp <- object@static.filter.params[[muttype]]$min.bulk.dp
    tiles <- grs.for.parallelization

    cat('Getting callable regions over', length(tiles), 'tiles.\n')

    # the 1-based columns, as read_depth_2sample() finds them
    tf <- Rsamtools::TabixFile(matrix.path)
    open(tf)
    header <- read_tabix_header(tf)
    close(tf)
    col.strings <- strsplit(header, '\t')[[1]]
    if (!(object@single.cell %in% col.strings))
        stop(paste('single cell sample', object@single.cell, 'not found in table'))
    if (!(object@bulk %in% col.strings))
        stop(paste('bulk sample', object@bulk, 'not found in table'))

    # Streamed in compiled code, the tiles shared among threads, each tile's
    # ranges kept in tile order. Runs are merged within each tile only, so a run crossing a tile boundary is two ranges, as when each
    # tile's ranges came from compute_callable_region() and were joined.
    chroms <- as.character(GenomeInfoDb::seqnames(tiles))
    pc <- perfcheck('callable runs', {
        runs <- .Call(C_callable_runs_regions, matrix.path,
            sprintf('%s:%d-%d', chroms, GenomicRanges::start(tiles), GenomicRanges::end(tiles)),
            as.numeric(GenomicRanges::start(tiles)), as.numeric(GenomicRanges::end(tiles)),
            2L, as.integer(which(col.strings == object@single.cell)),
            as.integer(which(col.strings == object@bulk)),
            as.numeric(min.sc.dp), as.numeric(min.bulk.dp), as.integer(scan2_threads()),
            PACKAGE="scan2")
        run.chroms <- chroms[runs$region]
        # seqlevels in order of first appearance, as c() of the tiles' ranges
        gr <- GRanges(seqnames=factor(run.chroms, levels=unique(run.chroms)),
            ranges=IRanges(start=runs$start, end=runs$end))
    }, report.mem=report.mem)
    cat(pc, '\n')

    list(regions=gr, sc.sample=object@single.cell, bulk.sample=object@bulk, min.sc.dp=min.sc.dp, min.bulk.dp=min.bulk.dp)
}


# The per-tile implementation that make_callable_regions() replaces, kept for
# the tests that compare the two.
make_callable_regions_r <- function(object, matrix.path, muttype=c('snv', 'indel'),
    grs.for.parallelization=analysis_set_tiling_for_parallelization(object),
    quiet=TRUE, report.mem=TRUE)
{
    muttype <- match.arg(muttype)
    min.sc.dp <- object@static.filter.params[[muttype]]$min.sc.dp
    min.bulk.dp <- object@static.filter.params[[muttype]]$min.bulk.dp

    cat('Getting callable regions using', length(grs.for.parallelization), 'chunks.\n')

    progressr::with_progress({
        p <- progressr::progressor(along=seq_along(grs.for.parallelization))
        p(amount=0, class='sticky', perfcheck(print.header=TRUE))
        xs <- future.apply::future_lapply(seq_along(grs.for.parallelization), function(i) {
            single_thread_blas(quiet=TRUE)  # forked/multisession workers do not inherit the limit
            gr <- grs.for.parallelization[i,]

            pc <- perfcheck(paste('compute_callable_region',i),
                g <- compute_callable_region(path=matrix.path, sc.sample=object@single.cell,
                    bulk.sample=object@bulk, min.sc.dp=min.sc.dp, min.bulk.dp=min.bulk.dp,
                    region=gr, quiet=quiet),
                report.mem=report.mem)
            p(class='sticky', amount=1, pc)

            g
        })
    }, enable=TRUE)

    gr <- do.call(c, xs)
    list(regions=gr, sc.sample=object@single.cell, bulk.sample=object@bulk, min.sc.dp=min.sc.dp, min.bulk.dp=min.bulk.dp)
}


#' Make permutations of a cell's mutations in parallel
#'
#' Generates `n.permutations` random sets of mutations matching the spectrum
#' of a cell's calls, within its callable regions, split over `n.chunks`
#' parallel jobs. Used by the SCAN2 pipeline step `make_permutations.R`.
#'
#' The permutations are divided about equally among the chunks; each chunk
#' runs [make_perms()] with [future.apply::future_lapply()] and
#' `future.seed`, which gives every chunk its own random stream, and the
#' results are joined with [concat_perms()]. The seed base is made from the
#' SHA-1 hash of `sc.sample`, so different cells get different random sites.
#' The defaults of `snv.N` and `indel.K` are tuned for 100 chunks and 10,000
#' permutations; lower them if the ratio of permutations to chunks is
#' smaller. A lower `snv.N` spends more time on `bedtools shuffle` overhead.
#' Permutation generation was removed with scan2's BSgenome dependency, so
#' this now stops with an error; it is to be rewritten outside scan2.
#'
#' @param sc.sample Name of the single cell.
#' @param muts A data.frame of the cell's mutations of one type (see
#'   [make_perms()]).
#' @param callable.bed Path to a BED file of the cell's callable regions.
#' @param genome.string Genome string.
#' @param genome.file Path to a bedtools genome file.
#' @param muttype `"snv"` or `"indel"`.
#' @param n.permutations Total number of permutation sets.
#' @param snv.N Random SNV sites per round (`n.sample` of [make_perms()]).
#' @param indel.K Indel generation scale (`k` of [make_perms()]); with
#'   1/50, about 10 of the rarest indel types are made per round.
#' @param n.chunks Number of parallel jobs.
#' @param quiet If `FALSE`, print progress of each chunk.
#' @param report.mem Passed to [perfcheck()].
#' @return Invisibly, the combined [make_perms()] result: a list with
#'   `total.solved`, `seed.base`, `seeds.used`, `muts` and `perms`.
#' @family pipeline entry points
#' @template ai-note
#' @keywords internal
#' @export
#' @examples
#' \dontrun{
#' # Permutation generation was removed: this now stops with an error
#' snvs <- passing(example_scan2(), muttype="snv")
#' permdata <- make_permuted_mutations("h25", muts=snvs,
#'     callable.bed="callable_regions.bed", genome.string="hs37d5",
#'     genome.file="hs37d5.genome", muttype="snv", n.permutations=1000)
#' }
make_permuted_mutations <- function(sc.sample, muts, callable.bed, genome.string, genome.file, muttype=c('snv', 'indel'),
    n.permutations=10000, snv.N=1e5, indel.K=1/50, n.chunks=100, quiet=TRUE, report.mem=TRUE)
{
    muttype <- match.arg(muttype)

    cat('Permuting mutations using', n.chunks, 'chunks.\n')
    cat('Parallelizing with', future::nbrOfWorkers(), 'cores.\n')

    # just bins the numbers 1..n.permutations into 'n.chunks' bins, where
    # the bin size is close to equal. i.e., divvy up the number of permutations
    # to solve roughly equally across chunks.
    if (n.chunks > 1)
        perms.per.chunk <- unname(table(cut(1:n.permutations, breaks=n.chunks)))
    else
        perms.per.chunk <- n.permutations

    # Simple, not great, method for generating a sample-unique value for
    # seed construction.
    seed.base <- strtoi(paste0('0x', substr(digest::sha1(sc.sample), 1, 7)))

    progressr::with_progress({
        p <- progressr::progressor(along=1:n.chunks)
        p(amount=0, class='sticky', perfcheck(print.header=TRUE))
        xs <- future.apply::future_lapply(1:n.chunks, function(i) {
            single_thread_blas(quiet=TRUE)  # forked/multisession workers do not inherit the limit
            pc <- perfcheck(paste('make_perms',i), {
                    # The only difference between SNV and indel is the control
                    # parameters - n.sample for SNVs and k for indels.
                    #if (muttype == 'snv') {
                        perms <- make_perms(muts=muts, callable=callable.bed,
                            genome.string=genome.string, genome.file=genome.file,
                            seed.base=seed.base,
                            muttype=muttype, desired.perms=perms.per.chunk[i],
                            quiet=quiet, n.sample=snv.N, k=indel.K)
                    #} else if (muttype == 'indel') {
                        #perms <- make_perms(muts=muts, callable=callable.bed,
                            #genome.string=genome.string, genome.file=genome.file,
                            #seed.base=seed.base,
                            #muttype=muttype, desired.perms=perms.per.chunk[i],
                            #quiet=quiet, k=indel.K)
                    #}
                },
                report.mem=report.mem)
            p(class='sticky', amount=1, pc)

            perms
        }, future.seed=0)  # this is REQUIRED for make_perms()
    }, enable=TRUE)

    concat_perms(xs)
}


#' Mutation signature-based rescue for a batch of cells
#'
#' Rescues likely true mutations that failed calling only as possible
#' pre-amplification artifacts, using the difference between the true
#' mutation signature and the artifact signature, for many cells at once.
#' The cells share one true signature built from all their high quality
#' calls. This is the SCAN2 pipeline's rescue step (`mutsig_rescue.R`).
#'
#' The steps are:
#'
#' 1. Load each object and keep its rescue candidates ([reduce_table()]).
#' 2. Build the true SBS96 and ID83 spectra from the cells' high quality
#'    calls ([get_high_quality_mutations()]) plus `add.muts`, unless
#'    `true.sig` is given. Mutation types with no calls are skipped.
#' 3. Load each object again, run [mutsig_rescue_one()] for each mutation
#'    type, and save it to its output file.
#'
#' Finally the signature homogeneity test p-values of all cells are
#' corrected for multiple testing, separately for SNVs and indels. Cells are
#' processed in parallel with [future.apply::future_lapply()]; this needs
#' about 6 GB of RAM per core.
#'
#' @param object.paths Character vector of paths to SCAN2 object `.rda`
#'   files. Its names must be the output paths, which must not exist yet.
#' @param add.muts Optional [data.table::data.table] of additional somatic
#'   mutations, with columns `muttype` and `mutsig`, for building the true
#'   signature: e.g. from other single cell projects or other technologies
#'   (NanoSeq, META-CS), if they share the same mutational processes. From
#'   other SCAN2 runs, use only VAF-based (`pass`) calls, not rescued ones.
#'   Use with care: technical biases or artifacts of other experiments can
#'   skew the signature.
#' @param rescue.target.fdr FDR cutoff for rescued mutations, applied to
#'   the signature-adjusted FDR.
#' @param artifact.sigs List with elements `snv` and `indel`: the *names* of
#'   variables holding the artifact signatures, found with [base::get()]. The
#'   defaults are signatures derived from 52 human neurons in Luquette et
#'   al. 2022, shipped as data sets.
#' @param true.sig Optional list with elements `snv` and `indel` of true
#'   signatures (as from `as_spectrum(sbs96(...))`); normally computed from
#'   the calls.
#' @param report.mem Passed to [perfcheck()].
#' @return A list: `muts`, a [data.table::data.table] of all VAF-based and
#'   rescued calls of the cells (with `sample` and `bulk.sample` columns and
#'   the cell's genotype column renamed `scgt`), and
#'   `sig.homogeneity.tests`, a table of the signature homogeneity test of
#'   each cell and mutation type with Bonferroni, Holm and Benjamini-Hochberg
#'   adjusted values. The rescued objects are written to the output files as
#'   a variable named `results`. An error if `object.paths` has no names, an
#'   output file exists or `add.muts` lacks columns.
#' @family pipeline entry points
#' @template ai-note
#' @export
#' @examples
#' \dontrun{
#' # Needs saved SCAN2 objects of real cells; about 6 GB of RAM per core
#' in.rdas <- c("cell1/scan2_object.rda", "cell2/scan2_object.rda")
#' out.rdas <- c("cell1/rescued_object.rda", "cell2/rescued_object.rda")
#' res <- mutsig_rescue(setNames(in.rdas, out.rdas), rescue.target.fdr=0.01)
#' res$sig.homogeneity.tests
#' }
mutsig_rescue <- function(object.paths, add.muts=NULL, rescue.target.fdr=0.01,
    artifact.sigs=list(snv=utils::data(snv.artifact.signature.v3),
                       indel=utils::data(indel.artifact.signature.v1)),
    true.sig=NULL, report.mem=TRUE)
{
    # object.paths - character vector of paths to SCAN2 object files (.rda). IMPORTANT:
    #     object.paths must be a NAMED VECTOR for which the element names point to the
    #     desired OUTPUT .RDA FILES and the elements themselves are the inputs.
    # Ensure that the user did set names for outputs
    if (is.null(names(object.paths)))
        stop('output RDAs must be specified in the `names()` of `object.paths`')

    # Ensure none of the output RDAs exist
    already.exists <- sapply(names(object.paths), file.exists)
    if (any(already.exists))
        stop(paste('these files specified in `names()` of `object.paths` already exist, please delete them and rerun this pipeline:', paste(names(object.paths)[already.exists], collapse=' ')))

    # Sanity check the add.muts table before doing any work
    use.add.muts <- FALSE
    if (!is.null(add.muts)) {
        if (!is.data.table(add.muts) ||
            !('muttype' %in% colnames(add.muts)) ||
            !('mutsig' %in% colnames(add.muts)))
            stop('add.muts must be a data.table with "muttype" and "mutsig" columns')
        use.add.muts <- TRUE
    }

    cat('Rescuing mutations by signature.\n')
    cat('Parallelizing with', future::nbrOfWorkers(), 'cores.\n')
    cat('WARNING: this pipeline requires ~6 GB of RAM per core due to data.table behavior that does not allow assignment by reference without first copying the entire table.\n')

    cat('Step 1. Getting high confidence mutations from', length(object.paths), 'SCAN2 objects.\n')
    progressr::with_progress({
        p <- progressr::progressor(along=seq_along(object.paths))
        p(amount=0, class='sticky', perfcheck(print.header=TRUE))
        gatks <- future.apply::future_lapply(seq_along(object.paths), function(i) {
            single_thread_blas(quiet=TRUE)  # forked/multisession workers do not inherit the limit
            pc <- perfcheck(paste('prepare.object',i), {
                x <- get(load(object.paths[i]))
                ret <- reduce_table(dat(x), target.fdr=x@call.mutations$target.fdr)
            }, report.mem=report.mem)
            p(class='sticky', amount=1, pc)

            # Do not return anything large (like the 1-3 GB complete SCAN2 object).
            # The main R process must keep memory use low so that future.apply()
            # forked children do not accidentally copy a process with very high
            # RAM usage.
            #
            # The @gatk table is small here because prepare.object takes a small
            # subset (~1000 entries out of ~1-10 million).
            ret
        })
    }, enable=TRUE)


    cat('Step 2. Building true mutation spectra.\n')
    muttypes <- c('snv', 'indel')
    true.sigs <- setNames(lapply(muttypes, function(mt) {
        # unless user specifies it, just the raw spectrum of calls
        if (!is.null(true.sig)) {
            return(true.sig[[mt]])
        } else {
            mutsigs <- do.call(c, lapply(gatks, function(gatk)
                get_high_quality_mutations(gatk, muttype=mt)$mutsig))

            if (use.add.muts) {
                extra <- add.muts[muttype == mt]$mutsig
                cat(mt, ':', length(extra), 'mutations taken from outside sources for true signature creation (add.muts)\n')
                mutsigs <- c(mutsigs, extra)
            }

            if (mt == 'snv') true.sig <- as_spectrum(sbs96(mutsigs))
            if (mt == 'indel') true.sig <- as_spectrum(id83(mutsigs))

            cat(mt, ': created true signature from', length(mutsigs), 'high confidence mutations.\n')
            return(true.sig)
        }
    }), muttypes)

    # Slim down memory usage as much as possible before fork()ing.
    rm(gatks)
    gc()

    # If there are no mutations of a particular type, skip it
    n.muts <- sapply(true.sigs, sum)
    if (any(n.muts == 0)) {
        for (mt in names(true.sigs[n.muts == 0])) {
            cat(mt, ': 0 mutations called across cells, skipping rescue for this mutation type.\n')
        }
        true.sigs <- true.sigs[n.muts > 0]
    }
        


    cat('Step3. Rescuing mutations and writing out new SCAN2 object RDA files.\n')
    progressr::with_progress({
        p <- progressr::progressor(along=seq_along(object.paths))
        p(amount=0, class='sticky', perfcheck(print.header=TRUE))
        results <- future.apply::future_lapply(seq_along(object.paths), function(i) {
            single_thread_blas(quiet=TRUE)  # forked/multisession workers do not inherit the limit
            # Summary of old note: do not add any new columns to x@gatk in this
            # lapply. Because the objects are loaded from disk, data.table will
            # duplicate the entire 2.5-3.0 Gb data.table if asked to add a column.
            pc <- perfcheck(paste('mutsig_rescue_one',i), {
                x <- get(load(object.paths[i]))
                for (mt in names(true.sigs)) {
                    x@mutsig.rescue[[mt]] <- mutsig_rescue_one(x,
                        muttype=mt,
                        artifact.sig=get(artifact.sigs[[mt]]),
                        true.sig=true.sigs[[mt]],
                        rescue.target.fdr=rescue.target.fdr)
                }
            }, report.mem=report.mem)
            p(class='sticky', amount=1, pc)

            results <- x
            save(results, file=names(object.paths)[i], compress=FALSE)

            # Make a MUCH smaller table that can be modified without duplication.
            calls.tab <- results@gatk[pass == TRUE | rescue == TRUE]
            calls.tab$sample <- results@single.cell
            calls.tab$bulk.sample <- results@bulk
            colnames(calls.tab)[colnames(calls.tab) == results@single.cell] <- 'scgt'
            ret <- list(
                sample=results@single.cell,
                muts=calls.tab,
                # one entry for each mutation type (snv, indel)
                sig.homogeneity.test=
                    setNames(lapply(results@mutsig.rescue, function(msr) msr$sig.homogeneity.test),
                        names(results@mutsig.rescue))
            )
            ret
        })
    }, enable=TRUE)

    # consolidate all SHT test p-values for multiple hypothesis testing correction
    # there are separate tests for snvs and indels; multiple hypothesis correction
    # should be applied to each separately.
    shts <- do.call(rbind, lapply(names(true.sigs), function(mt) {
        sht <- data.table(sample=sapply(results, function(r) r$sample),
                          muttype=mt,
                          sig.homogeneity.test=sapply(results, function(r) r$sig.homogeneity.test[[mt]]))
        sht$bonferroni <- p.adjust(p=sht$sig.homogeneity.test, method='bonferroni')
        sht$holm <- p.adjust(p=sht$sig.homogeneity.test, method='holm')
        sht$bh.fdr <- p.adjust(p=sht$sig.homogeneity.test, method='fdr')
        sht
    }))

    list(muts=do.call(rbind, lapply(results, function(r) r$muts)),
         sig.homogeneity.tests=shts)
}



#' Combine permutations across cells
#'
#' Loads the permutation files of several cells and merges them by
#' permutation number: permutation `i` of the result holds permutation `i`
#' of every cell, as one sorted [GenomicRanges::GRanges]. The result is the
#' null set for testing enrichment of a group of cells' mutations. Used by
#' the SCAN2 pipeline step `combine_permutations.R`.
#'
#' To join chunks of one cell's permutations, use [concat_perms()] instead.
#' All files must contain the same number of permutations. Memory use can
#' be large (about 5 GB for the 52 neurons of the PTA paper) because the data
#' are copied to each worker.
#'
#' @param perm.files Paths to `.rda` files, each holding one cell's
#'   [make_permuted_mutations()] result.
#' @param genome.string Genome string, for the Seqinfo of the result.
#' @param report.mem Passed to [perfcheck()].
#' @return A list: `seed.info`, a data.frame of the sample, file and seeds
#'   used for each file, and `zperml`, a [GenomicRanges::GRangesList] with
#'   one element per permutation, each with metadata columns `mutsig` and
#'   `perm.id`. An error if the files hold different numbers of
#'   permutations.
#' @family pipeline entry points
#' @template ai-note
#' @keywords internal
#' @export
#' @examples
#' \dontrun{
#' # Needs permutation files made by the pipeline
#' p <- combine_permutations(c("cell1_perms.rda", "cell2_perms.rda"),
#'     genome.string="hs37d5")
#' p$zperml
#' }
combine_permutations <- function(perm.files, genome.string, report.mem=TRUE) {
    genome.seqinfo <- genome_string_to_seqinfo_object(genome.string)

    cat('Combining permutations from', length(perm.files), 'samples.\n')
    cat('Parallelizing with', future::nbrOfWorkers(), 'cores.\n')

    progressr::with_progress({
        p <- progressr::progressor(along=seq_along(perm.files))
        p(amount=0, class='sticky', perfcheck(print.header=TRUE))
        data <- future.apply::future_lapply(perm.files, function(f) {
            single_thread_blas(quiet=TRUE)  # forked/multisession workers do not inherit the limit
            pc <- perfcheck(paste('load', substr(f, max(1, nchar(f)-20), nchar(f))),
                permdata <- get(load(f)),
                report.mem=report.mem)
            p(class='sticky', amount=1, pc)
            list(
                seed.info=data.frame(sample=permdata$muts[1,]$sample,
                    file=f, seed.used=permdata$seeds.used),
                # keep only necessary columns to reduce mem usage
                perms=lapply(permdata$perms, function(p) p[, c('chr', 'pos', 'mutsig')])
            )
        })
    })
    
    seed.info <- do.call(rbind, lapply(data, function(d) d$seed.info))
    if (sum(duplicated(seed.info$seed.used)) != 0)
        warning('detected duplicate seeds, there may be a problem in how you supplied seed.base to permtool.R!')

    perml <- lapply(data, function(d) d$perms)
    if (any(sapply(perml, length) != length(perml[[1]])))
        stop('all permutation files must contain the same number of permutations')

    # perml can be very large (~5G for the 52 PTA paper neurons) and needs to
    # be copied once for every thread. There is probably a better way to divide
    # this to avoid copies.
    progressr::with_progress({
        p <- progressr::progressor(along=seq_along(perml[[1]]))
        p(amount=0, class='sticky', perfcheck(print.header=TRUE))
        zperml <- GenomicRanges::GRangesList(future.apply::future_lapply(seq_along(perml[[1]]), function(i) {
            single_thread_blas(quiet=TRUE)  # forked/multisession workers do not inherit the limit
            pc <- perfcheck(paste('restructure permutations', i), {
                z <- lapply(perml, function(ps) ps[[i]])
                names(z) <- NULL # GRanges c() won't combine things with different names
                # the permutations are now dataframes, not GRanges, so rbind and convert
                z <- do.call(rbind, z)
                gz <- GenomicRanges::GRanges(seqnames=z$chr, ranges=IRanges(start=z$pos, width=1),
                    seqinfo=genome.seqinfo)
                gz$mutsig <- z$mutsig
                gz <- sort(GenomeInfoDb::sortSeqlevels(gz))
                gz$perm.id <- i
            }, report.mem=report.mem & i %% 100 == 0)
            # only report on every 100th to reduce noise. isn't exactly correct because
            # indexes aren't handled in order.
            if (i %% 100 == 0) p(class='sticky', amount=100, pc)

            gz
        }))
    })
    list(seed.info=seed.info, zperml=zperml)
}
