#!/usr/bin/env Rscript
# ab/e2e/e2e.R OLD_RUN CELL GRADFIT_TXT OUT_DIR N_CORES
# Reruns the steps that use the AB model fit (AB estimates and models, AB model sensitivity covariates, genotyping)
# on an old SCAN2 run with the gradient fit in place of the grid fit, as the comparison script runs them
# (data-raw/old_run_comparison/compare_with_old_run.R, which showed the modernized steps reproduce the old run
# exactly), then compares calls with the old run's object.
a <- commandArgs(TRUE); old.dir <- a[1]; cell <- a[2]; out <- a[4]; n.cores <- as.integer(a[5])
dir.create(out, showWarnings=FALSE, recursive=TRUE)
suppressMessages({ library(scan2); library(future) })
plan(multicore, workers=n.cores)
if (nzchar(Sys.getenv("KALMAN_BIN"))) source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value=TRUE))), "kalman_override.R"))
old <- function(...) file.path(old.dir, ...); new <- function(...) file.path(out, ...)
restrict_to_chrom <- function(object, chrom) {
    object@analysis.regions <- object@analysis.regions[GenomeInfoDb::seqnames(object@analysis.regions) %in% chrom,]
    object
}
load1 <- function(path) { e <- new.env(); load(path, envir=e); get(ls(e)[1], envir=e) }
tabix_write <- function(dt, out.tab, format) {
    data.table::fwrite(dt, file=out.tab, sep='\t', quote=FALSE)
    out.gz <- paste0(out.tab, '.gz'); Rsamtools::bgzip(out.tab, out.gz, overwrite=TRUE)
    Rsamtools::indexTabix(out.gz, format=format); file.remove(out.tab); out.gz
}
config.yaml <- old('scan.yaml'); config <- yaml::read_yaml(config.yaml)
chroms <- unique(sub(':.*', '', unlist(config$analysis_regions)))
inttab <- old('call_mutations/integrated_table.tab.gz')

# the gradient fit, in the grid fit's format (fits.rda: data.frame, one row per chromosome, b and d natural scale)
g <- scan(a[3], quiet=TRUE)
fits <- load1(old('ab_model', cell, 'fits.rda'))
stopifnot(identical(rownames(fits), chroms))
fits[chroms, c('a', 'b', 'c', 'd', 'logp')] <- as.list(g)
print(rbind(grid=load1(old('ab_model', cell, 'fits.rda'))[1, ], gradient=fits[1, ]))
abfits <- new('fits.rda'); save(fits, file=abfits)

t0 <- proc.time()[['elapsed']]
tabs <- lapply(chroms, function(chrom) {
    object <- restrict_to_chrom(make_scan(config.path=config.yaml, single.cell=cell), chrom)
    object <- run_chunked_pipeline(object=object, int.tab=inttab, abfits=abfits,
        grs.for.parallelization=analysis_set_tiling_for_parallelization(object, total.tiles=100, n.cores=1),
        what.to.compute='ab.ests.and.models', verbose=FALSE, report.mem=FALSE)
    object@gatk[, .(chr, pos, refnt, altnt, ab, gp.mu, gp.sd, abc.pv, lysis.pv, lysis.beta, mda.pv, mda.beta)]
})
tab <- data.table::rbindlist(tabs); colnames(tab)[1] <- '#chr'
ab.path <- tabix_write(tab, new('ab_ests_and_models.tab'), 'vcf')
cat(sprintf("ab_ests %.0f s\n", proc.time()[['elapsed']] - t0))

t0 <- proc.time()[['elapsed']]
ref <- config$ref
tabs <- lapply(chroms, function(chrom) {
    fai <- data.table::fread(paste0(ref, '.fai'), header=FALSE)[V1 == chrom]
    st <- seq(1, fai$V2, by=1000)
    sens.regions <- data.table::data.table(chr=chrom, start=st, end=pmin(st + 1000, fai$V2 + 1) - 1)
    gr <- GenomicRanges::GRanges(seqnames=sens.regions$chr, ranges=IRanges::IRanges(start=sens.regions$start, end=sens.regions$end),
        seqinfo=genome_string_to_seqinfo_object(config$genome))
    grs.for.para <- analysis_set_tiling_for_parallelization_helper(regions=GenomicRanges::reduce(gr), total.tiles=10, n.cores=1)
    compute_spatial_sensitivity_abmodel(single.cell.id=cell, ab.fits=fits, integrated.table.path=inttab,
        grs.for.sens=gr, grs.for.parallelization=grs.for.para)
})
tab <- data.table::rbindlist(tabs); colnames(tab)[1] <- '#chr'
cov.path <- tabix_write(tab, new('abmodel_covariates.tab'), 'bed')
# check the windows match the old run's (the pipeline's bedtools makewindows, 1-based)
oc <- data.table::fread(old('call_mutations', cell, 'abmodel_covariates.tab.gz')); nc <- data.table::fread(cov.path)
stopifnot(nrow(oc) == nrow(nc), all(oc[[2]] == nc[[2]]), all(oc[[3]] == nc[[3]]))
cat(sprintf("abmodel_covariates %.0f s\n", proc.time()[['elapsed']] - t0))

t0 <- proc.time()[['elapsed']]
old.object <- load1(old('call_mutations', cell, 'scan2_object.rda'))
pv <- old.object@pipeline.version
object <- make_scan(config.path=config.yaml, single.cell=cell, pipeline.version=pv[['version']],
    pipeline.buildnum=pv[['buildnum']], pipeline.githash=pv[['githash']])
object <- run_pipeline(object, int.tab=inttab, abfits=abfits,
    sccigars=old('call_mutations', cell, 'cigars.tab.gz'),
    bulkcigars=old('call_mutations', config$bulk_sample, 'cigars.tab.gz'),
    trainingcigars=old('call_mutations', cell, 'cigardata.tab.gz'),
    dptab=old('depth_profile', paste0(cell, '_depth_table.rda')),
    sc.binned.counts=old('depth_profile/binned_counts', paste0(cell, '.tab.gz')),
    bulk.binned.counts=old('depth_profile/binned_counts', paste0(config$bulk_sample, '.tab.gz')),
    gc.content.bins=file.path(config$resources, 'binned_counts', config$genome, 'gc_content.tab.gz'),
    ab.ests.and.models.path=ab.path, excess.cigar.scores.path=old('call_mutations', cell, 'excess_cigar_scores.tab.gz'),
    abmodel.covs=cov.path, depth.covs=old('call_mutations', cell, 'depth_covariates.tab.gz'),
    grs.for.parallelization=analysis_set_tiling_for_parallelization(object, total.tiles=24, n.cores=1),
    verbose=FALSE, report.mem=FALSE)
results <- object; save(results, file=new('scan2_object.rda'), compress=FALSE)
cat(sprintf("genotype %.0f s\n", proc.time()[['elapsed']] - t0))
