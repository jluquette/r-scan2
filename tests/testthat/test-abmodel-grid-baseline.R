# The grid search (abmodel_mode('legacy') and 'legacy-fast' use its likelihood)
# must reproduce the original r-scan2 1.2.13 grid fit exactly: the final fit and
# every sampled log-likelihood. See data-raw/grid_fit_baseline. 1.2.13 was run on
# x86-64 macOS and x86-64 Linux: their math libraries round a few log-likelihoods
# differently in the last bit, so each has its own baseline. Coverage builds
# (covr sets R_COVR=true) compile without optimization, which also moves the
# last bit, so they compare with a tolerance. The RNG state left
# afterward is not compared: it depends on the future.apply version (1.20, which
# recorded the baseline, and 1.21 leave it in different places) even though both
# draw the same numbers for the fit.

test_that("the grid-search AB fit reproduces r-scan2 1.2.13", {
    linux <- identical(Sys.info()[['sysname']], 'Linux')
    base <- readRDS(test_path('baselines',
        if (linux) 'grid_fit_legacy_tiny_v1.2.13_linux.rds' else 'grid_fit_legacy_tiny_v1.2.13.rds'))
    f <- function(name) system.file('extdata', paste0('legacy_tiny_', name), package='scan2')
    old.plan <- future::plan(future::sequential)
    on.exit(future::plan(old.plan), add=TRUE)
    si <- genome_string_to_seqinfo_object('hs37d5')
    set.seed(4)
    capture.output(r <- abmodel_fit_one_chrom(path=f('integrated_table.tab.gz'), sc.sample='h25',
        chrom='22', genome.seqinfo=si, n.chunks=3, n.logp.samples.per.chunk=7,
        hsnp.tilesize=20, n.tiles=4, refine.n.steps=3, refine.top.n=5))
    fit <- as.data.frame(r$fit)
    samples <- lapply(r$refine.records, function(x) as.data.frame(x$logp.samples))
    expect_identical(length(samples), length(base$logp.samples))
    exact <- is_x86_64() && (linux || identical(Sys.info()[['sysname']], 'Darwin')) &&
        !identical(Sys.getenv('R_COVR'), 'true')
    if (exact) {
        expect_identical(fit, base$fit)
        expect_identical(samples, base$logp.samples)
    } else {
        expect_equal(fit, base$fit, tolerance=1e-12)
        expect_equal(samples, base$logp.samples, tolerance=1e-12)
    }
})
