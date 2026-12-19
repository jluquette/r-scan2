# infer_gp1() and compute_pvs_and_betas() run compiled and threaded
# (libscantk: src/libscantk/src/infer_gp.c, mut_models.c); they must give results identical to
# infer_gp1_r() and compute_pvs_and_betas_r(), the R implementations, for
# any number of threads.

gp_test_data <- function() {
    x <- example_scan2()
    h <- x@gatk[training.site == TRUE & muttype == "snv"]
    fit <- x@ab.fits[unique(h$chr), , drop=FALSE]
    # training SNPs (leave-one-out), candidates, window midpoints (not whole
    # numbers) and sites before, after and far outside the training SNPs
    lo <- min(h$pos); hi <- max(h$pos)
    sites <- rbind(h[1:60, .(pos=as.numeric(pos))],
        x@gatk[somatic.candidate == TRUE, .(pos=as.numeric(pos))],
        data.table::data.table(pos=c(1, lo - 2e5, lo - 5e4, h$pos[10] + 0.5,
            (lo + hi) / 2 + 0.5, hi + 5e4, hi + 3e5)))
    list(sites=sites, h=h, fit=fit)
}

test_that("compiled infer_gp1 matches the R implementation exactly", {
    d <- gp_test_data()
    # The compiled code runs its BLAS single-threaded, as the pipeline runs
    # the R version; a threaded dpotrf() can differ in the last bits.
    single_thread_blas(quiet=TRUE)
    r <- infer_gp1_r(d$sites, d$fit, d$h)
    for (n in c(1L, 3L)) {
        z <- infer_gp1(d$sites, d$fit, d$h, n.threads=n)
        expect_identical(colnames(z), c("gp.mu", "gp.sd"))
        expect_identical(unname(z), unname(r))
    }
})

test_that("compiled infer_gp1 handles empty inputs as the R implementation does", {
    d <- gp_test_data()
    expect_identical(infer_gp1(d$sites[0], d$fit, d$h), infer_gp1_r(d$sites[0], d$fit, d$h))
})

test_that("compiled compute_pvs_and_betas matches the R implementation exactly", {
    x <- example_scan2()
    g <- x@gatk[!is.na(gp.mu)][seq(1, by=7, length.out=150)]
    mu <- match_ab(af=g$af, gp.mu=g$gp.mu)
    # plus a missing alt count, alt > dp, dp = 0, a missing gp.mu and
    # extreme allele balances
    alt <- c(g$scalt, NA, 5, 0, 0, 3, 2)
    dp <- c(g$dp, 10, 3, 0, 5, 8, 30)
    mu <- c(mu, 0.1, 0.2, 0.3, 40, NA, -700)
    sd <- c(g$gp.sd, 1, 1, 1, 0.5, 1, 1e-3)
    r <- compute_pvs_and_betas_r(alt, dp, mu, sd, verbose=FALSE)
    for (n in c(1L, 3L))
        expect_identical(compute_pvs_and_betas(alt, dp, mu, sd, verbose=FALSE, n.threads=n), r)
    # the R implementation fails on empty input (callers check first); so
    # does the compiled one, with the same error
    e0 <- numeric(0)
    expect_identical(tryCatch(compute_pvs_and_betas(e0, e0, e0, e0, verbose=FALSE), error=conditionMessage),
        tryCatch(compute_pvs_and_betas_r(e0, e0, e0, e0, verbose=FALSE), error=conditionMessage))
})

test_that("run_chunked_pipeline() threads as many as the future plan's workers", {
    skip_if_not(parallelly::supportsMulticore(), 'multicore futures are not supported here')
    old.plan <- future::plan(future::multicore, workers=3)
    on.exit(future::plan(old.plan), add=TRUE)
    withr::local_options(scan2.threads=NULL)
    expect_identical(scan2:::scan2_threads(), 3L)
    withr::local_options(scan2.threads=2L)   # the option wins
    expect_identical(scan2:::scan2_threads(), 2L)
    future::plan(future::sequential)
    withr::local_options(scan2.threads=NULL)
    expect_identical(scan2:::scan2_threads(), 1L)
})
