#!/usr/bin/env Rscript
# dev/abfit/server_extract.R: run in an old SCAN2 pipeline output directory (the scan2 version that made it),
# to gather what the AB-model fit test needs, without the integrated table:
#   Rscript server_extract.R RUN_DIR OUT_DIR [CELL ...]
# For each single cell (default: all in scan.yaml) and each chromosome in config$chrs, writes
#   OUT_DIR/<cell>.hsnps.tsv.gz: chrom, pos, hap1, hap2, tile (the tile id if the grid fit used that SNP, else 0;
#   tiles chosen exactly as the pipeline did: abmodel.downsample.hsnps, 100 SNPs per tile, n.tiles from the config)
# and copies the grid fit outputs ab_model/<cell>/{fits,fit_details}.rda (and ab_model_gradient/<cell>/ if any).
suppressMessages(library(scan2))
a <- commandArgs(TRUE); run <- a[1]; out <- a[2]; dir.create(out, showWarnings=FALSE, recursive=TRUE)
config <- yaml::read_yaml(file.path(run, 'scan.yaml'))
cells <- if (length(a) > 2) a[-(1:2)] else names(config$sc_bams)
si <- genome.string.to.seqinfo.object(config$genome)
n.tiles <- config$abmodel_hsnp_n_tiles
inttab <- file.path(run, 'call_mutations/integrated_table.tab.gz')
for (s in cells) {
    res <- list()
    for (chrom in as.character(config$chrs)) {
        h <- read.training.hsnps(path=inttab, sample.id=s, region=as(si[chrom,], 'GRanges'))
        if (nrow(h) == 0) next
        t <- abmodel.downsample.hsnps(h, hsnp.tilesize=100, n.tiles=n.tiles, verbose=FALSE)
        h$tile <- 0L
        h$tile[match(t$pos, h$pos)] <- t$tile.id
        res[[chrom]] <- h[, .(chrom=chrom, pos, hap1=phased.hap1, hap2=phased.hap2, tile)]
    }
    data.table::fwrite(data.table::rbindlist(res), file.path(out, paste0(s, '.hsnps.tsv.gz')), sep='\t')
    for (d in c('ab_model', 'ab_model_gradient')) {
        src <- file.path(run, d, s)
        if (dir.exists(src)) {
            dst <- file.path(out, d, s); dir.create(dst, showWarnings=FALSE, recursive=TRUE)
            file.copy(list.files(src, pattern='\\.rda$', full.names=TRUE), dst)
        }
    }
    cat(s, sum(sapply(res, nrow)), 'training hSNPs\n')
}
