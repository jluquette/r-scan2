# ab/e2e/cmp3.R: per cell, grid rerun vs gradient rerun vs Kalman (Matern-5/2, whole chromosome) rerun:
# AB values, p-values, FDRs, calls, training-site passes, burden, and the AB estimates' agreement
suppressMessages(library(scan2))
load1 <- function(p) { e <- new.env(); load(p, envir=e); get(ls(e)[1], envir=e) }
cols <- c('ab', 'gp.mu', 'gp.sd', 'abc.pv', 'lysis.pv', 'mda.pv', 'lysis.fdr', 'mda.fdr')
for (s in c('4643_neuron3', '4643_neuron31', '4643_neuron5')) {
    ob <- list(grid=load1(file.path('out_grid', s, 'scan2_object.rda')),
               grad=load1(file.path('out_grad', s, 'scan2_object.rda')),
               kal=load1(file.path('out_kalman', s, 'scan2_object.rda')))
    cat('\n==', s, '\n')
    pr <- list(c('grid', 'grad'), c('grid', 'kal'))
    cat(sprintf('%-10s %30s %30s %8s\n', 'column', 'grid vs gradient: max|diff|', 'grid vs Kalman: max|diff|', 'cor'))
    for (col in cols) { v <- sapply(pr, function(p) { x <- ob[[p[1]]]@gatk[[col]]; y <- ob[[p[2]]]@gatk[[col]]
        sprintf('%.3g (median %.2g)', max(abs(x - y), na.rm=TRUE), median(abs(x - y), na.rm=TRUE)) })
        cc <- cor(ob$grid@gatk[[col]], ob$kal@gatk[[col]], use='complete.obs')
        cat(sprintf('%-10s %30s %30s %8.4f\n', col, v[1], v[2], cc)) }
    # somatic candidates only (where calls are made)
    sc <- ob$grid@gatk$somatic.candidate %in% TRUE
    d <- abs(ob$grid@gatk$ab[sc] - ob$kal@gatk$ab[sc])
    cat(sprintf('somatic candidates %d: |ab diff| median %.3g, 90%% %.3g, max %.3g\n', sum(sc), median(d), quantile(d, 0.9), max(d)))
    for (mt in c('snv', 'indel')) {
        key <- function(o) o@gatk[muttype == mt & pass == TRUE, paste(chr, pos, refnt, altnt)]
        k <- lapply(ob, key)
        cat(sprintf('%s pass: grid %d grad %d kalman %d; grid vs kalman: only grid %s, only kalman %s\n', mt,
            length(k$grid), length(k$grad), length(k$kal),
            paste(setdiff(k$grid, k$kal), collapse=', '), paste(setdiff(k$kal, k$grid), collapse=', ')))
        tp <- sapply(ob, function(o) sum(o@gatk[muttype == mt]$training.pass, na.rm=TRUE))
        cat(sprintf('%s training.pass: grid %d grad %d kalman %d\n', mt, tp[1], tp[2], tp[3]))
        b <- sapply(ob, function(o) { x <- o@mutburden[[mt]]$autosomal; x$burden[2] })
        cat(sprintf('%s burden (middle row): grid %.2f grad %.2f kalman %.2f\n', mt, b[1], b[2], b[3]))
    }
}
