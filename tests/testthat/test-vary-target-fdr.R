# vary_target_fdr() works out the target-FDR-independent parts once and sorts
# the sites that can pass by their larger FDR. It must equal the version that
# reruns call_mutations() and compute_mutburden() per target FDR,
# vary_target_fdr_r(): the same metrics, calls and warnings, at target FDRs
# that fall exactly on site FDRs (ties), with NA FDRs, and without changing
# the object.

collect <- function(expr) {
    w <- character(0)
    value <- withCallingHandlers(expr, warning=function(cnd) {
        w <<- c(w, conditionMessage(cnd))
        invokeRestart('muffleWarning')
    })
    list(value=value, warnings=w)
}

for (td in c('legacy_tiny', 'hg38_tiny')) {
    test_that(paste("one-pass vary_target_fdr() equals the per-FDR version,", td), {
        old.plan <- future::plan(future::sequential)
        on.exit(future::plan(old.plan), add=TRUE)
        x <- data.table::copy(run_testpipe(td, legacy=FALSE))
        g <- x@gatk
        # target FDRs on the larger FDR of candidate sites (ties at t), plus
        # a grid; and sites with NA FDRs
        site.fdrs <- g[somatic.candidate == TRUE & !is.na(lysis.fdr) & !is.na(mda.fdr), pmax(lysis.fdr, mda.fdr)]
        fdrs <- c(10^seq(-5, 0, length.out=6), head(sort(unique(site.fdrs)), 5))
        set.seed(3)
        na.rows <- sample(which(g$somatic.candidate %in% TRUE), 3)
        g[na.rows[1], lysis.fdr := NA_real_]
        g[na.rows[2], mda.fdr := NaN]
        tr <- which(g$resampled.training.site %in% TRUE)
        g[tr[1:2], lysis.fdr := NA_real_]

        before <- digest::digest(x@gatk)
        n <- collect(vary_target_fdr(x, target.fdrs=fdrs, progress=FALSE))
        expect_identical(digest::digest(x@gatk), before)   # object not changed
        r <- collect(vary_target_fdr_r(data.table::copy(x), target.fdrs=fdrs, progress=FALSE))
        expect_identical(n$value, r$value)
        expect_identical(n$warnings, r$warnings)
        expect_gt(nrow(n$value$calls), 0)
    })
}
