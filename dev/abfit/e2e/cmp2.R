# ab/e2e/cmp2.R: per cell, differences old run vs grid rerun (the reproduction noise floor) and grid rerun vs
# gradient rerun (the effect of the fit), in AB values, p-values, FDRs, calls, training-site passes and burden
suppressMessages(library(scan2))
load1 <- function(p) { e <- new.env(); load(p, envir=e); get(ls(e)[1], envir=e) }
R <- '/private/tmp/claude-501/s/876509533004/scratchpad/scan2orig/runs/b4643_full'
cols <- c('ab', 'gp.mu', 'gp.sd', 'abc.pv', 'lysis.pv', 'mda.pv', 'lysis.fdr', 'mda.fdr', 'nt', 'na')
for (s in c('4643_neuron3', '4643_neuron31', '4643_neuron5')) {
    ob <- list(old=load1(file.path(R, 'call_mutations', s, 'scan2_object.rda')),
               grid=load1(file.path('out_grid', s, 'scan2_object.rda')),
               grad=load1(file.path('out_grad', s, 'scan2_object.rda')))
    cat('\n==', s, '\n')
    pr <- list(c('old', 'grid'), c('grid', 'grad'))
    cat(sprintf('%-10s %24s %24s\n', 'max|diff|', 'old vs grid rerun', 'grid vs gradient'))
    for (col in cols) { v <- sapply(pr, function(p)
        sprintf('%.3g (%d changed)', max(abs(ob[[p[1]]]@gatk[[col]] - ob[[p[2]]]@gatk[[col]]), na.rm=TRUE),
                sum(abs(ob[[p[1]]]@gatk[[col]] - ob[[p[2]]]@gatk[[col]]) > 1e-6, na.rm=TRUE)))
        cat(sprintf('%-10s %24s %24s\n', col, v[1], v[2])) }
    for (mt in c('snv', 'indel')) {
        key <- function(o, w) o@gatk[muttype == mt & get(w) == TRUE, paste(chr, pos, refnt, altnt)]
        cat(sprintf('%s pass: old %d grid %d grad %d; grid vs grad differ %d\n', mt, length(key(ob$old, 'pass')),
            length(key(ob$grid, 'pass')), length(key(ob$grad, 'pass')),
            length(union(setdiff(key(ob$grid, 'pass'), key(ob$grad, 'pass')), setdiff(key(ob$grad, 'pass'), key(ob$grid, 'pass'))))))
        cat(sprintf('%s training.pass: old %d grid %d grad %d\n', mt, sum(ob$old@gatk[muttype == mt]$training.pass, na.rm=TRUE),
            sum(ob$grid@gatk[muttype == mt]$training.pass, na.rm=TRUE), sum(ob$grad@gatk[muttype == mt]$training.pass, na.rm=TRUE)))
        b <- sapply(ob, function(o) { x <- o@mutburden[[mt]]$autosomal; x$burden[2] })
        cat(sprintf('%s burden (middle row): old %.2f grid %.2f grad %.2f\n', mt, b[1], b[2], b[3]))
    }
}
