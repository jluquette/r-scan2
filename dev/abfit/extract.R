# ab/extract.R RUN OUTDIR: training hSNPs on chr22 of each single cell (old scan2, as the pipeline reads them),
# all of them and the 250 tiles of 100 the grid fit used (seed 1), plus the pipeline's grid fit; as TSV.
suppressMessages(library(scan2))
a <- commandArgs(TRUE); run <- a[1]; out <- a[2]
config <- yaml::read_yaml(file.path(run, 'scan.yaml'))
region <- as(genome.string.to.seqinfo.object(config$genome)['22',], 'GRanges')
for (s in names(config$sc_bams)) {
    h <- read.training.hsnps(path=file.path(run, 'call_mutations/integrated_table.tab.gz'), sample.id=s, region=region)
    data.table::fwrite(h[, .(pos, hap1=phased.hap1, hap2=phased.hap2)], file.path(out, paste0(s, '.all.tsv')), sep='\t')
    t <- abmodel.downsample.hsnps(h, hsnp.tilesize=100, n.tiles=250, verbose=FALSE)
    data.table::fwrite(t[, .(pos, hap1=phased.hap1, hap2=phased.hap2, tile=tile.id)], file.path(out, paste0(s, '.tiles.tsv')), sep='\t')
    f <- file.path(run, 'ab_model', s, 'fit_22.rda')
    if (file.exists(f)) { e <- new.env(); load(f, envir=e); fit <- get(ls(e)[1], envir=e)
        data.table::fwrite(as.data.frame(fit$fit), file.path(out, paste0(s, '.gridfit.tsv')), sep='\t') }
    cat(s, nrow(h), nrow(t), '\n')
}
