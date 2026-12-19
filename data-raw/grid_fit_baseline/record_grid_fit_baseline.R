# fit.R OUT.rds: a small grid fit of legacy_tiny h25 chr22, old (scan2 1.2) or new API
suppressMessages(library(scan2))
out <- commandArgs(TRUE)[1]
ext <- 'inst/extdata/'
future::plan(future::sequential)
old <- exists('abmodel.fit.one.chrom')
si <- if (old) genome.string.to.seqinfo.object('hs37d5') else genome_string_to_seqinfo_object('hs37d5')
fit1 <- if (old) abmodel.fit.one.chrom else abmodel_fit_one_chrom
set.seed(4)
capture.output(r <- fit1(path=paste0(ext, 'legacy_tiny_integrated_table.tab.gz'), sc.sample='h25', chrom='22',
    genome.seqinfo=si, n.chunks=3, n.logp.samples.per.chunk=7, hsnp.tilesize=20, n.tiles=4,
    refine.n.steps=3, refine.top.n=5))
saveRDS(list(fit=as.data.frame(r$fit), logp.samples=lapply(r$refine.records, function(x) as.data.frame(x$logp.samples)),
    rng=.Random.seed), out)
print(r$fit, digits=17)
