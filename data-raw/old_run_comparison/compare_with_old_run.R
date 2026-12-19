#!/usr/bin/env Rscript
# Compare the modernized package with a run of the pre-modernization SCAN2
# pipeline (SCAN2 f0c8f3f with r-SCAN2 980f158, or any run of that era).
#
# Each pipeline step that runs R is repeated here with the modernized
# functions on the OLD run's own inputs, and its output is compared with the
# old output. Inputs are never taken from an earlier step of this script, so a
# difference points at one step instead of spreading to every later one.
# Outputs are first compared byte for byte (decompressed); when they differ,
# column by column (tables) or slot by slot (R objects).
#
# Run it through run_comparison.sh, which first adds the mutation signature
# channel column to the mmq60/mmq1 tables (the old pipeline computed the
# channels in R; the modernized package reads them from the tables) and
# remakes the covariate window BED files the old run deleted.
#
# Usage: compare_with_old_run.R old_run_dir prepared_dir out_dir n.cores [ steps ]
#   steps: comma-separated subset of
#     integrate,pregenotype,ab_ests,excess_cigar,abmodel_covariates,
#     depth,genotype,summary,abfits
#   Default: all but abfits (the AB model grid search, about 1 CPU-hour per
#   cell and chromosome; out of scope for Phase 11 but still a pipeline step).

args <- commandArgs(trailingOnly=TRUE)
if (length(args) < 4)
    stop("usage: compare_with_old_run.R old_run_dir prepared_dir out_dir n.cores [ steps ]")
old.dir <- normalizePath(args[1])
prep.dir <- normalizePath(args[2])
out.dir <- args[3]
n.cores <- as.integer(args[4])
all.steps <- c('integrate', 'pregenotype', 'ab_ests', 'excess_cigar',
    'abmodel_covariates', 'depth', 'genotype', 'summary', 'abfits')
steps <- if (length(args) > 4) strsplit(args[5], ',')[[1]] else setdiff(all.steps, 'abfits')
if (!all(steps %in% all.steps))
    stop(paste('unknown steps:', paste(setdiff(steps, all.steps), collapse=', ')))

# The tiling for parallelization depends on the number of workers, and AB
# estimates near tile edges depend on the tiling (the chunk-edge effect, on
# the bug list for Phase 12). The pipeline gives these steps 1 thread
# (Snakemake `threads: 1`), so tile as for 1 worker whatever n.cores is.
# Change this to compare with a run whose rules had more threads.
pipeline.tiling.cores <- 1

dir.create(out.dir, recursive=TRUE, showWarnings=FALSE)
out.dir <- normalizePath(out.dir)

suppressMessages(library(scan2))
suppressMessages(library(future))

# Accepted output change: until 35b9666 (Phase 5b, D2), segment_cbs() always
# called DNAcopy::segment() with undo.splits='sdundo', whatever the preset
# said. This changes only the summary's binned.counts segmentation, a
# diagnostic output that no other step uses, so it is reported as EXPECTED.
# SCAN2_COMPARE_OLD_UNDO_SPLITS=true restores the old call for this run, to
# show it is the only cause of those differences.
if (identical(Sys.getenv('SCAN2_COMPARE_OLD_UNDO_SPLITS'), 'true')) {
    f <- scan2::segment_cbs
    body(f) <- parse(text=sub('undo.splits *= *undo.splits', "undo.splits='sdundo'",
        paste(deparse(body(f)), collapse='\n')))[[1]]
    stopifnot(grepl("undo.splits = \"sdundo\"", paste(deparse(body(f)), collapse=' '), fixed=TRUE))
    utils::assignInNamespace('segment_cbs', f, ns='scan2')
    cat("segment_cbs() patched: undo.splits='sdundo' (the old behavior)\n")
}
plan(multicore, workers=n.cores)

old <- function(...) file.path(old.dir, ...)
new <- function(...) file.path(out.dir, ...)
config.yaml <- old('scan.yaml')
config <- yaml::read_yaml(config.yaml)
bulk <- config$bulk_sample
cells <- names(config$sc_bams)
chroms <- unique(sub(':.*', '', unlist(config$analysis_regions)))

cat(sprintf("scan2 %s from %s\nold run: %s\ncells: %s; chromosomes: %s; %d cores\n\n",
    as.character(utils::packageVersion('scan2')), find.package('scan2'),
    old.dir, paste(cells, collapse=', '), paste(chroms, collapse=', '), n.cores))


# ---------------------------------------------------------------------------
# Comparison helpers

# Each result is also appended to the report file at once, so a failure
# later in the run keeps what was already compared.
cmp.results <- list()
report.path <- new('comparison_report.tsv')
if (file.exists(report.path)) file.remove(report.path)
record <- function(step, what, status, detail='') {
    row <- data.table::data.table(step=step, what=what, status=status, detail=detail)
    cmp.results[[length(cmp.results) + 1]] <<- row
    data.table::fwrite(row, file=report.path, sep='\t', append=file.exists(report.path))
    cat(sprintf("  %-22s %-10s %s\n", what, status, detail))
}

timed <- function(step, expr) {
    cat(sprintf("[%s] %s\n", format(Sys.time(), '%H:%M:%S'), step))
    t0 <- proc.time()[['elapsed']]
    force(expr)
    cat(sprintf("  (%.1f s)\n", proc.time()[['elapsed']] - t0))
}

# Tables: identical decompressed bytes, else a per-column count of differing
# values (NA-aware, exact). Column order and names are reported too.
compare_tables <- function(step, what, new.path, old.path) {
    rd <- function(p) if (grepl('\\.gz$', p)) readLines(gzfile(p)) else readLines(p)
    if (identical(rd(new.path), rd(old.path)))
        return(record(step, what, 'IDENTICAL'))
    n <- data.table::fread(new.path)
    o <- data.table::fread(old.path)
    if (nrow(n) != nrow(o))
        return(record(step, what, 'DIFFERENT', sprintf('rows: new %d, old %d', nrow(n), nrow(o))))
    msgs <- c()
    if (!identical(names(n), names(o)))
        msgs <- c(msgs, sprintf('columns only new: [%s] only old: [%s]%s',
            paste(setdiff(names(n), names(o)), collapse=' '),
            paste(setdiff(names(o), names(n)), collapse=' '),
            if (setequal(names(n), names(o))) ' (same set, different order)' else ''))
    for (col in intersect(names(n), names(o))) {
        a <- n[[col]]; b <- o[[col]]
        nd <- sum(xor(is.na(a), is.na(b)) | (!is.na(a) & !is.na(b) & a != b))
        if (nd > 0) msgs <- c(msgs, sprintf('%s: %d values differ', col, nd))
    }
    if (length(msgs) > 0 && setequal(names(n), names(o))) {
        # Multithreaded BLAS in the old run (see README) changes results in
        # the last bits: report differences no larger than 1e-12 apart.
        num <- names(n)[sapply(n, is.double) & sapply(o, is.double)]
        other.ok <- all(sapply(setdiff(names(n), num), function(col) identical(n[[col]], o[[col]])))
        maxd <- if (length(num)) max(sapply(num, function(col) max(c(0, abs(n[[col]] - o[[col]])), na.rm=TRUE))) else 0
        na.ok <- all(sapply(num, function(col) identical(is.na(n[[col]]), is.na(o[[col]]))))
        if (other.ok && na.ok && maxd <= 1e-12)
            return(record(step, what, 'WITHIN 1e-12', sprintf('max abs difference %.3g; %s', maxd, paste(msgs, collapse='; '))))
    }
    record(step, what, if (length(msgs) == 0) 'SAME VALUES' else 'DIFFERENT',
        if (length(msgs) == 0) 'text differs (formatting only)' else paste(msgs, collapse='; '))
}

# R objects: identical(), else a per-slot (S4) or per-element (list) report;
# data.table slots get the per-column report.
describe_difference <- function(a, b) {
    if (data.table::is.data.table(a) && data.table::is.data.table(b)) {
        if (nrow(a) != nrow(b)) return(sprintf('rows: new %d, old %d', nrow(a), nrow(b)))
        cols <- union(names(a), names(b))
        d <- sapply(cols, function(col) {
            if (!(col %in% names(a))) return('only old')
            if (!(col %in% names(b))) return('only new')
            x <- a[[col]]; y <- b[[col]]
            if (identical(x, y)) return(NA_character_)
            if (is.numeric(x) && is.numeric(y)) {
                nd <- sum(xor(is.na(x), is.na(y)) | (!is.na(x) & !is.na(y) & x != y))
                if (nd == 0) return('same values, different type')
                return(sprintf('%d differ (max abs %.3g)', nd, max(abs(x - y), na.rm=TRUE)))
            }
            nd <- sum(as.character(x) != as.character(y), na.rm=TRUE)
            sprintf('%d differ', nd)
        })
        d <- d[!is.na(d)]
        return(paste(sprintf('%s: %s', names(d), d), collapse='; '))
    }
    ae <- all.equal(a, b, tolerance=0, check.attributes=TRUE)
    paste(head(if (isTRUE(ae)) 'equal but not identical (attributes/types)' else ae, 3), collapse=' | ')
}

# EQUAL: all.equal() at zero tolerance, but not identical(). This happens
# when only environments (of formulas and closures, e.g. in glm fits) or
# data.table's internal self-reference pointer differ, which identical()
# compares by address.
compare_objects <- function(step, what, a, b) {
    if (identical(a, b))
        return(record(step, what, 'IDENTICAL'))
    if (isTRUE(all.equal(a, b, tolerance=0)))
        return(record(step, what, 'EQUAL', 'differs only in environments or pointers'))
    if (isS4(a) && isS4(b)) {
        sn <- union(methods::slotNames(a), methods::slotNames(b))
        for (s in sn) {
            sa <- tryCatch(methods::slot(a, s), error=function(e) structure('<missing>', class='missing.slot'))
            sb <- tryCatch(methods::slot(b, s), error=function(e) structure('<missing>', class='missing.slot'))
            if (identical(sa, sb)) next
            if (isTRUE(all.equal(sa, sb, tolerance=0))) next
            if (step == 'summary' && s == 'binned.counts')
                record(step, paste0(what, '@', s), 'EXPECTED',
                    paste('accepted: undo.splits fix (35b9666); diagnostic only.', describe_difference(sa, sb)))
            else
                record(step, paste0(what, '@', s), 'DIFFERENT', describe_difference(sa, sb))
        }
        return(invisible())
    }
    if (is.list(a) && is.list(b) && !data.table::is.data.table(a) && !is.null(names(a))) {
        for (nm in union(names(a), names(b)))
            if (!isTRUE(all.equal(a[[nm]], b[[nm]], tolerance=0)))
                record(step, paste0(what, '$', nm), 'DIFFERENT', describe_difference(a[[nm]], b[[nm]]))
        return(invisible())
    }
    record(step, what, 'DIFFERENT', describe_difference(a, b))
}

load1 <- function(path) { e <- new.env(); load(path, envir=e); get(ls(e)[1], envir=e) }

# Summaries hold data.tables compressed to raw vectors (qs in the old package,
# qs2 now; decompress_dt() reads both). Compare the contents, and not the
# version of the package that made the summary.
decompress_all <- function(x) {
    if (is.raw(x)) return(decompress_dt(x))
    if (is.list(x) && !is.data.frame(x) && length(x)) x[] <- lapply(x, decompress_all)
    x
}
comparable_summary <- function(s) {
    s@package.version <- 'not compared'
    for (sl in methods::slotNames(s))
        methods::slot(s, sl) <- decompress_all(methods::slot(s, sl))
    s
}

# SCAN2 objects: the version of the package that made the object differs by
# design, and glm fits record the expression passed as `data` (renamed
# variables change it, not the fit). Remove both before comparing.
drop_glm_calls <- function(x) {
    if (inherits(x, 'glm')) { x$call <- NULL; return(x) }
    if (is.list(x) && !is.data.frame(x) && length(x)) x[] <- lapply(x, drop_glm_calls)
    x
}
comparable_object <- function(x) {
    x@package.version <- 'not compared'
    x@spatial.sensitivity <- drop_glm_calls(x@spatial.sensitivity)
    x
}

tabix_write <- function(dt, out.tab, format) {
    data.table::fwrite(dt, file=out.tab, sep='\t', quote=FALSE)
    out.gz <- paste0(out.tab, '.gz')
    Rsamtools::bgzip(out.tab, out.gz, overwrite=TRUE)
    Rsamtools::indexTabix(file=out.gz, format=format, comment='#')
    out.gz
}

restrict_to_chrom <- function(object, chrom) {
    object@analysis.regions <- object@analysis.regions[GenomeInfoDb::seqnames(object@analysis.regions) %in% chrom,]
    object
}


# ---------------------------------------------------------------------------
# Steps. Each mirrors the old pipeline script named in its comment.

# integrate_tables.R
if ('integrate' %in% steps) timed('integrate', {
    dummy <- make_scan(config.path=config.yaml)
    panel <- if (is.null(config$cross_sample_panel)) NULL else config$cross_sample_panel
    x <- make_integrated_table(dummy, file.path(prep.dir, 'mmq60.tab.gz'),
        file.path(prep.dir, 'mmq1.tab.gz'), old('call_mutations/phase_info.tab.gz'), panel=panel)
    write_integrated_table(inttab=x$gatk, out.tab=new('integrated_table.tab'),
        out.tab.gz=new('integrated_table.tab.gz'), overwrite=TRUE)
    compare_tables('integrate', 'integrated_table', new('integrated_table.tab.gz'), old('call_mutations/integrated_table.tab.gz'))
    compare_objects('integrate', 'resampling.details', x$resampling.details,
        load1(old('call_mutations/germline_resampling_details.rda')))
})

for (cell in cells) {
    dir.create(new(cell), showWarnings=FALSE)
    inttab <- old('call_mutations/integrated_table.tab.gz')
    sccigars <- old('call_mutations', cell, 'cigars.tab.gz')
    bulkcigars <- old('call_mutations', bulk, 'cigars.tab.gz')
    abfits <- old('ab_model', cell, 'fits.rda')

    # pregenotyping.R
    if ('pregenotype' %in% steps) timed(paste('pregenotype', cell), {
        s <- make_scan(config.path=config.yaml, single.cell=cell)
        s <- read_integrated_table(s, inttab, quiet=TRUE)
        s <- add_cigar_data(s, sccigars, bulkcigars, quiet=TRUE)
        null.sites <- cigar_get_null_sites(s, legacy=TRUE)
        null.sites <- null.sites[, .(chr, pos, refnt, altnt, muttype, M.cigars, ID.cigars, HS.cigars, other.cigars, dp.cigars, M.cigars.bulk, ID.cigars.bulk, HS.cigars.bulk, other.cigars.bulk, dp.cigars.bulk)]
        compute_cigar_scores(null.sites)
        for (mt in c('snv', 'indel')) {
            null.sites.mt <- null.sites[muttype == mt]
            id <- cigar_emp_score(training=null.sites.mt, test=null.sites.mt, which='id', quiet=TRUE, legacy=TRUE)
            hs <- cigar_emp_score(training=null.sites.mt, test=null.sites.mt, which='hs', quiet=TRUE, legacy=TRUE)
            null.sites[muttype == mt, c('id.score', 'hs.score') := list(id, hs)]
        }
        colnames(null.sites)[1] <- '#chr'
        f <- tabix_write(null.sites, new(cell, 'cigardata.tab'), 'vcf')
        compare_tables('pregenotype', paste(cell, 'cigardata'), f, old('call_mutations', cell, 'cigardata.tab.gz'))
    })

    # compute_ab_ests_and_models.R, one job per chromosome as the pipeline runs it
    if ('ab_ests' %in% steps) timed(paste('ab_ests', cell), {
        tabs <- lapply(chroms, function(chrom) {
            object <- restrict_to_chrom(make_scan(config.path=config.yaml, single.cell=cell), chrom)
            object <- run_chunked_pipeline(object=object, int.tab=inttab, abfits=abfits,
                grs.for.parallelization=analysis_set_tiling_for_parallelization(object, total.tiles=100, n.cores=pipeline.tiling.cores),
                what.to.compute='ab.ests.and.models', verbose=FALSE, report.mem=FALSE)
            object@gatk[, .(chr, pos, refnt, altnt, ab, gp.mu, gp.sd, abc.pv, lysis.pv, lysis.beta, mda.pv, mda.beta)]
        })
        tab <- data.table::rbindlist(tabs)
        colnames(tab)[1] <- '#chr'
        f <- tabix_write(tab, new(cell, 'ab_ests_and_models.tab'), 'vcf')
        compare_tables('ab_ests', paste(cell, 'ab_ests_and_models'), f, old('call_mutations', cell, 'ab_ests_and_models.tab.gz'))
    })

    # compute_excess_cigar_scores.R
    if ('excess_cigar' %in% steps) timed(paste('excess_cigar', cell), {
        tabs <- lapply(chroms, function(chrom) {
            object <- restrict_to_chrom(make_scan(config.path=config.yaml, single.cell=cell), chrom)
            object <- run_chunked_pipeline(object=object, int.tab=inttab,
                sccigars=sccigars, bulkcigars=bulkcigars,
                trainingcigars=old('call_mutations', cell, 'cigardata.tab.gz'),
                grs.for.parallelization=analysis_set_tiling_for_parallelization(object, total.tiles=100, n.cores=pipeline.tiling.cores),
                what.to.compute='excess.cigar', verbose=FALSE, report.mem=FALSE)
            object@gatk[, .(chr, pos, refnt, altnt, muttype, id.score, hs.score)]
        })
        tab <- data.table::rbindlist(tabs)
        colnames(tab)[1] <- '#chr'
        f <- tabix_write(tab, new(cell, 'excess_cigar_scores.tab'), 'vcf')
        compare_tables('excess_cigar', paste(cell, 'excess_cigar_scores'), f, old('call_mutations', cell, 'excess_cigar_scores.tab.gz'))
    })

    # snakemake/scripts/abmodel_covariates.R
    if ('abmodel_covariates' %in% steps) timed(paste('abmodel_covariates', cell), {
        ab.fits <- load1(abfits)
        tabs <- lapply(chroms, function(chrom) {
            sens.regions <- data.table::fread(file.path(prep.dir, paste0('covariate_windows.', chrom, '.bed.gz')))
            colnames(sens.regions) <- c('chr', 'start', 'end')
            sens.regions$end <- sens.regions$end - 1
            gr.sens.regions <- GenomicRanges::GRanges(seqnames=sens.regions$chr,
                ranges=IRanges::IRanges(start=sens.regions$start, end=sens.regions$end),
                seqinfo=genome_string_to_seqinfo_object(config$genome))
            grs.for.para <- analysis_set_tiling_for_parallelization_helper(
                regions=GenomicRanges::reduce(gr.sens.regions), total.tiles=10,
                n.cores=pipeline.tiling.cores)
            compute_spatial_sensitivity_abmodel(single.cell.id=cell, ab.fits=ab.fits,
                integrated.table.path=inttab, grs.for.sens=gr.sens.regions,
                grs.for.parallelization=grs.for.para)
        })
        tab <- data.table::rbindlist(tabs)
        colnames(tab)[1] <- '#chr'
        f <- tabix_write(tab, new(cell, 'abmodel_covariates.tab'), 'bed')
        compare_tables('abmodel_covariates', paste(cell, 'abmodel_covariates'), f, old('call_mutations', cell, 'abmodel_covariates.tab.gz'))
    })

    # scripts/summarize_depth_gather.R
    if ('depth' %in% steps) timed(paste('depth', cell), {
        sex.chroms <- genome_string_to_chroms(config$genome, group='sex')
        in.txts <- old('depth_profile', cell, paste0(chroms, '_depth_table.txt'))
        dptabs <- lapply(in.txts, function(fname) {
            header <- strsplit(strsplit(readLines(fname, n=1), '\t')[[1]], '=')
            vals <- as.list(setNames(sapply(header, `[`, 2), sapply(header, `[`, 1)))
            m <- as.matrix(read.csv(fname, skip=1, header=FALSE, sep='\t'))
            dimnames(m) <- setNames(list(0:vals$sc_max_depth, 0:vals$bulk_max_depth),
                c(vals$sc_sample, vals$bulk_sample))
            vals$dptab <- as.table(m)
            vals
        })
        names(dptabs) <- sapply(dptabs, function(dpt) dpt$chrom)
        e <- new.env()
        load(old('depth_profile', paste0(cell, '_depth_table.rda')), envir=e)
        compare_objects('depth', paste(cell, 'dptab'),
            Reduce(`+`, lapply(dptabs[!(names(dptabs) %in% sex.chroms)], function(dpt) dpt$dptab)), e$dptab)
        compare_objects('depth', paste(cell, 'dptabs.sex'),
            lapply(dptabs[names(dptabs) %in% sex.chroms], function(dpt) dpt$dptab), e$dptabs.sex)
    })

    # call_mutations.R (the genotype rule)
    if ('genotype' %in% steps) timed(paste('genotype', cell), {
        old.object <- load1(old('call_mutations', cell, 'scan2_object.rda'))
        pv <- old.object@pipeline.version   # the run's scan2 version, build and git hash
        object <- make_scan(config.path=config.yaml, single.cell=cell,
            pipeline.version=pv[['version']], pipeline.buildnum=pv[['buildnum']],
            pipeline.githash=pv[['githash']])
        object <- run_pipeline(object,
            int.tab=inttab, abfits=abfits,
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
            grs.for.parallelization=analysis_set_tiling_for_parallelization(object, total.tiles=24, n.cores=pipeline.tiling.cores),
            verbose=FALSE, report.mem=FALSE)
        results <- object
        save(results, file=new(cell, 'scan2_object.rda'), compress=FALSE)
        compare_objects('genotype', paste(cell, 'scan2_object'), comparable_object(object), comparable_object(old.object))
    })

    # summarize_object.R: summarizes the OLD scan2 object, so only the
    # summarization code is compared
    if ('summary' %in% steps) timed(paste('summary', cell), {
        smry <- make_summary_scan2(load1(old('call_mutations', cell, 'scan2_object.rda')), quiet=TRUE, preserve.object=FALSE)
        compare_objects('summary', paste(cell, 'summary'), comparable_summary(smry),
            comparable_summary(load1(old('call_mutations', cell, 'summary_object.rda'))))
    })

    # snakemake/scripts/abmodel_scatter_chrom_tiled_script.R
    if ('abfits' %in% steps) timed(paste('abfits', cell), {
        s <- make_scan(config.path=config.yaml, single.cell=cell)
        for (chrom in chroms) {
            f <- compute_ab_fits(s, path=inttab, chroms=chrom, n.tiles=config$abmodel_hsnp_n_tiles, mode="legacy")
            compare_objects('abfits', paste(cell, 'fit', chrom), f, load1(old('ab_model', cell, paste0('fit_', chrom, '.rda'))))
        }
    })
}

report <- data.table::rbindlist(cmp.results)
cat('\nSummary by step:\n')
    print(report[, .(checks=.N, identical=sum(status == 'IDENTICAL'),
    equal=sum(status %in% c('EQUAL', 'SAME VALUES')), within.1e12=sum(status == 'WITHIN 1e-12'),
    expected=sum(status == 'EXPECTED'),
    different=sum(status == 'DIFFERENT')), by=step])
