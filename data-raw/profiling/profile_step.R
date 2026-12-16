#!/usr/bin/env Rscript
# Run one R step of the SCAN2 pipeline for one cell with the installed scan2,
# on the inputs of an existing pipeline run, and report its time and memory.
# Optionally profile it with Rprof. Outputs are written but not compared (see
# data-raw/old_run_comparison for that).
#
# The steps and their settings mirror data-raw/old_run_comparison, which
# mirrors the pipeline scripts. Run it once per step in a fresh R process
# (profile_steps.sh does), so each measurement starts from a clean heap.
#
# Usage: profile_step.R old_run_dir prepared_dir out_dir step cell n.cores
#                       max_region_start rprof
#   step: noop, integrate, pregenotype, ab_ests, excess_cigar, abmodel_covariates,
#         genotype, summary
#   max_region_start: keep only analysis regions starting at or before this
#         position (Inf = all); measuring two sizes separates fixed costs
#         from costs that grow with the genome
#   rprof: true to write an Rprof profile (memory and line profiling) of the
#         step to out_dir/<step>.<cell>.Rprof
#
# Prints one line "PROFILE<TAB>key=value..." with the step's elapsed and CPU
# seconds (step only, after package loading) and R's heap peak (gc max used,
# MB). The process's peak RSS comes from the caller (/usr/bin/time).

args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 8)
    stop('usage: profile_step.R old_run_dir prepared_dir out_dir step cell n.cores max_region_start rprof')
old.dir <- normalizePath(args[1]); prep.dir <- normalizePath(args[2]); out.dir <- args[3]
step <- args[4]; cell <- args[5]; n.cores <- as.integer(args[6])
max.start <- as.numeric(args[7]); rprof <- identical(args[8], 'true')
dir.create(out.dir, recursive=TRUE, showWarnings=FALSE)
out.dir <- normalizePath(out.dir)

t.load <- proc.time()
suppressMessages(library(scan2))
suppressMessages(library(future))
if (n.cores > 1) plan(multicore, workers=n.cores) else plan(sequential)
# Threads for the compiled code (infer_gp1()), separate from future workers.
options(scan2.threads=as.integer(Sys.getenv('SCAN2_THREADS', '1')))
t.load <- (proc.time() - t.load)[['elapsed']]

# SCAN2_REPORT_MEM=true: the genotype step prints R's memory after each
# pipeline step (perfcheck) and the size of every part of the final object.
report.mem <- identical(Sys.getenv('SCAN2_REPORT_MEM'), 'true')
# scan2's perfcheck() calls gc(reset=TRUE) and then reads 'max used', which
# the reset has just set to 'used', so it never shows a step's peak. For
# profiling, use a copy that resets before the step and reads the peak after.
if (report.mem) {
    perfcheck_peak <- function(msg, expr, print.header=FALSE, report.mem=TRUE) {
        if (print.header) return('step | mem MB | peak MB | time s')
        gc(full=TRUE, reset=TRUE)
        t <- system.time(eval(expr))
        g <- gc(full=TRUE)
        mb <- function(col) sum(g[, which(colnames(g) == col) + 1])
        sprintf('PEAK\t%s\t%.1f\t%.1f\t%.1f', msg, mb('used'), mb('max used'), t[['elapsed']])
    }
    utils::assignInNamespace('perfcheck', perfcheck_peak, ns='scan2')
}
report_object_sizes <- function(object) {
    mb <- function(x) as.numeric(utils::object.size(x)) / 2^20
    cat('OBJSIZE\tslot\tMB\n')
    for (sl in methods::slotNames(object)) {
        v <- methods::slot(object, sl)
        cat(sprintf('OBJSIZE\t%s\t%.1f\n', sl, mb(v)))
        if (is.list(v) && !is.data.frame(v) && length(v) > 0)
            for (nm in names(v)) cat(sprintf('OBJSIZE\t%s$%s\t%.1f\n', sl, nm, mb(v[[nm]])))
    }
    g <- object@gatk
    cat(sprintf('GATK\t%d rows, %d columns\n', nrow(g), ncol(g)))
    sz <- sort(sapply(g, mb), decreasing=TRUE)
    for (nm in names(sz)) cat(sprintf('GATKCOL\t%s\t%s\t%.2f\n', nm, class(g[[nm]])[1], sz[[nm]]))
}

old <- function(...) file.path(old.dir, ...)
new <- function(...) file.path(out.dir, paste(step, cell, ..., sep='.'))

# The run's config, with the analysis regions cut down to max.start.
config <- yaml::read_yaml(old('scan.yaml'))
starts <- as.numeric(sub('.*:([0-9]+)-.*', '\\1', unlist(config$analysis_regions)))
config$analysis_regions <- as.list(unlist(config$analysis_regions)[starts <= max.start])
config.yaml <- tempfile(fileext='.yaml')
yaml::write_yaml(config, config.yaml)
chroms <- unique(sub(':.*', '', unlist(config$analysis_regions)))
bulk <- config$bulk_sample
inttab <- old('call_mutations/integrated_table.tab.gz')
sccigars <- old('call_mutations', cell, 'cigars.tab.gz')
bulkcigars <- old('call_mutations', bulk, 'cigars.tab.gz')
abfits <- old('ab_model', cell, 'fits.rda')
load1 <- function(path) { e <- new.env(); load(path, envir=e); get(ls(e)[1], envir=e) }
# As in the comparison: tile as the pipeline did for these 1-thread steps.
tiling.cores <- 1

restrict <- function(object, chrom) {
    object@analysis.regions <- object@analysis.regions[GenomeInfoDb::seqnames(object@analysis.regions) %in% chrom,]
    object
}

run_step <- switch(step,
    noop=function() NULL,  # loading R and scan2 only: the floor of every step and worker
    integrate=function() {
        dummy <- make_scan(config.path=config.yaml)
        x <- make_integrated_table(dummy, file.path(prep.dir, 'mmq60.tab.gz'),
            file.path(prep.dir, 'mmq1.tab.gz'), old('call_mutations/phase_info.tab.gz'), panel=NULL)
        write_integrated_table(inttab=x$gatk, out.tab=new('tab'), out.tab.gz=new('tab.gz'), overwrite=TRUE)
    },
    pregenotype=function() {
        s <- make_scan(config.path=config.yaml, single.cell=cell)
        s <- read_integrated_table(s, inttab, quiet=TRUE)
        s <- add_cigar_data(s, sccigars, bulkcigars, quiet=TRUE)
        null.sites <- cigar_get_null_sites(s, legacy=TRUE)
        null.sites <- null.sites[, .(chr, pos, refnt, altnt, muttype, M.cigars, ID.cigars, HS.cigars, other.cigars, dp.cigars, M.cigars.bulk, ID.cigars.bulk, HS.cigars.bulk, other.cigars.bulk, dp.cigars.bulk)]
        compute_cigar_scores(null.sites)
        for (mt in c('snv', 'indel')) {
            ns <- null.sites[muttype == mt]
            id <- cigar_emp_score(training=ns, test=ns, which='id', quiet=TRUE, legacy=TRUE)
            hs <- cigar_emp_score(training=ns, test=ns, which='hs', quiet=TRUE, legacy=TRUE)
            null.sites[muttype == mt, c('id.score', 'hs.score') := list(id, hs)]
        }
        data.table::fwrite(null.sites, file=new('tab'), sep='\t')
    },
    ab_ests=function() for (chrom in chroms) {
        object <- restrict(make_scan(config.path=config.yaml, single.cell=cell), chrom)
        object <- run_chunked_pipeline(object=object, int.tab=inttab, abfits=abfits,
            grs.for.parallelization=analysis_set_tiling_for_parallelization(object, total.tiles=100, n.cores=tiling.cores, quiet=TRUE),
            what.to.compute='ab.ests.and.models', verbose=FALSE, report.mem=FALSE)
        data.table::fwrite(object@gatk[, .(chr, pos, refnt, altnt, ab, gp.mu, gp.sd, abc.pv, lysis.pv, lysis.beta, mda.pv, mda.beta)], file=new(chrom, 'tab'), sep='\t')
    },
    excess_cigar=function() for (chrom in chroms) {
        object <- restrict(make_scan(config.path=config.yaml, single.cell=cell), chrom)
        object <- run_chunked_pipeline(object=object, int.tab=inttab, sccigars=sccigars, bulkcigars=bulkcigars,
            trainingcigars=old('call_mutations', cell, 'cigardata.tab.gz'),
            grs.for.parallelization=analysis_set_tiling_for_parallelization(object, total.tiles=100, n.cores=tiling.cores, quiet=TRUE),
            what.to.compute='excess.cigar', verbose=FALSE, report.mem=FALSE)
        data.table::fwrite(object@gatk[, .(chr, pos, refnt, altnt, muttype, id.score, hs.score)], file=new(chrom, 'tab'), sep='\t')
    },
    abmodel_covariates=function() {
        ab.fits <- load1(abfits)
        for (chrom in chroms) {
            w <- data.table::fread(file.path(prep.dir, paste0('covariate_windows.', chrom, '.bed.gz')))
            colnames(w) <- c('chr', 'start', 'end')
            w <- w[start <= max.start]
            w$end <- w$end - 1
            gr <- GenomicRanges::GRanges(seqnames=w$chr, ranges=IRanges::IRanges(start=w$start, end=w$end),
                seqinfo=genome_string_to_seqinfo_object(config$genome))
            grs.para <- analysis_set_tiling_for_parallelization_helper(regions=GenomicRanges::reduce(gr),
                total.tiles=10, n.cores=tiling.cores, quiet=TRUE)
            cov <- compute_spatial_sensitivity_abmodel(single.cell.id=cell, ab.fits=ab.fits,
                integrated.table.path=inttab, grs.for.sens=gr, grs.for.parallelization=grs.para)
            data.table::fwrite(cov, file=new(chrom, 'tab'), sep='\t')
        }
    },
    genotype=function() {
        object <- make_scan(config.path=config.yaml, single.cell=cell)
        object <- run_pipeline(object, int.tab=inttab, abfits=abfits,
            sccigars=sccigars, bulkcigars=bulkcigars,
            trainingcigars=old('call_mutations', cell, 'cigardata.tab.gz'),
            dptab=old('depth_profile', paste0(cell, '_depth_table.rda')),
            sc.binned.counts=old('depth_profile/binned_counts', paste0(cell, '.tab.gz')),
            bulk.binned.counts=old('depth_profile/binned_counts', paste0(bulk, '.tab.gz')),
            gc.content.bins=file.path(config$resources, 'binned_counts', config$genome, 'gc_content.tab.gz'),
            ab.ests.and.models.path=old('call_mutations', cell, 'ab_ests_and_models.tab.gz'),
            excess.cigar.scores.path=old('call_mutations', cell, 'excess_cigar_scores.tab.gz'),
            abmodel.covs=old('call_mutations', cell, 'abmodel_covariates.tab.gz'),
            depth.covs=old('call_mutations', cell, 'depth_covariates.tab.gz'),
            grs.for.parallelization=analysis_set_tiling_for_parallelization(object, total.tiles=24, n.cores=tiling.cores, quiet=TRUE),
            verbose=FALSE, report.mem=report.mem)
        if (report.mem) report_object_sizes(object)
        results <- object
        save(results, file=new('rda'), compress=FALSE)
    },
    summary=function() {
        # The pipeline summarizes the genotype step's object; use the old
        # run's (identical, see old_run_comparison). Region subsetting does
        # not apply here.
        x <- load1(old('call_mutations', cell, 'scan2_object.rda'))
        smry <- make_summary_scan2(x, quiet=TRUE, preserve.object=FALSE)
        save(smry, file=new('rda'), compress=FALSE)
    },
    stop(paste('unknown step', step)))

invisible(gc(reset=TRUE))
if (rprof)
    Rprof(new('Rprof'), interval=0.02, memory.profiling=TRUE, line.profiling=TRUE)
t0 <- proc.time()
utils::capture.output(suppressWarnings(run_step()))
t1 <- proc.time() - t0
if (rprof) Rprof(NULL)
g <- gc(); heap <- sum(g[, ncol(g)])  # 'max used' (Mb) of Ncells + Vcells since the reset

cat(sprintf('PROFILE\tstep=%s\tcell=%s\tcores=%d\tmax_start=%s\tregions=%d\tload_s=%.1f\telapsed_s=%.1f\tuser_s=%.1f\tsys_s=%.1f\tchild_user_s=%.1f\theap_peak_mb=%.0f\n',
    step, cell, n.cores, format(max.start), length(config$analysis_regions), t.load,
    t1[['elapsed']], t1[['user.self']], t1[['sys.self']],
    sum(t1[c('user.child', 'sys.child')], na.rm=TRUE), heap))
