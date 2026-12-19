# Replaces scan2's infer_gp1() with the Kalman (Matern, state-space) AB estimator, for the e2e comparison.
# The fit (a, b, c, d) is read as Matern parameters (amplitudes exp(a), exp(c); lengths b, d).
# Every call uses ALL of the chromosome's training hSNPs (KALMAN_HSNPS/<cell>.<chr>.tsv: pos, hap1, hap2), not the
# slice the caller passes (which must be a subset); a site at a training hSNP's position is estimated with that hSNP
# left out (cavity), as infer_gp1 leaves it out.
kalman_infer_gp1 <- function(ssnvs, fit, hsnps, flank=1e5, max.hsnps=150, verbose=FALSE, n.threads=1L) {
    if (nrow(ssnvs) == 0) return(cbind(gp.mu=numeric(0), gp.sd=numeric(0)))
    chrom <- as.character(ssnvs$chr[1])
    if (is.null(ssnvs$chr)) stop('kalman_infer_gp1: ssnvs needs a chr column')
    key <- paste0(Sys.getenv('KALMAN_CELL'), '.', chrom)
    cache <- get0('.kalman_cache', envir=globalenv(), ifnotfound=list())
    h <- cache[[key]]
    if (is.null(h)) {
        h <- data.table::fread(file.path(Sys.getenv('KALMAN_HSNPS'), paste0(key, '.tsv')))
        cache[[key]] <- h; assign('.kalman_cache', cache, envir=globalenv())
    }
    if (nrow(hsnps) > 0 && !all(hsnps$pos %in% h$pos)) stop('kalman_infer_gp1: caller hSNPs not in the chromosome table')
    q <- sort(unique(ssnvs$pos[!(ssnvs$pos %in% h$pos)]))
    rows <- rbind(h[, .(pos, hap1, hap2)], data.table::data.table(pos=q, hap1=0L, hap2=0L))
    rows <- rows[order(pos)]
    tin <- tempfile(fileext='.tsv'); tout <- tempfile(fileext='.tsv')
    data.table::fwrite(rows, tin, sep='\t')
    args <- c('predict', tin, sprintf('%.17g', c(fit$a, fit$b, fit$c, fit$d)))
    st <- system2(Sys.getenv('KALMAN_BIN'), args, stdout=tout, stderr=FALSE)
    if (st != 0) stop('kalman failed')
    p <- data.table::fread(tout); unlink(c(tin, tout))
    # rows at training hSNPs: leave-one-out columns; other rows have no reads, where loo == plain
    m <- match(ssnvs$pos, p$pos)
    cbind(gp.mu=p$loo.mean[m], gp.sd=p$loo.sd[m])
}
assignInNamespace('infer_gp1', kalman_infer_gp1, ns='scan2')
cat('infer_gp1 replaced by the Kalman estimator (', Sys.getenv('KALMAN_BIN'), ', nu ', Sys.getenv('KALMAN_NU', '5'), '/2)\n', sep='')
