# Allele balance model modes: kernels, Kalman likelihood and estimator, gradient fit.

# Synthetic training hSNPs: a smooth latent AB, binomial read counts.
sim_hsnps <- function(n=300, seed=1, chr='22') {
    withr::with_seed(seed, {
        pos <- sort(sample(1e6, n))
        f <- 1.2 * sin(pos / 6e4) + 0.3 * sin(pos / 3e3)
        dp <- rpois(n, 12)
        h1 <- rbinom(n, dp, 1 / (1 + exp(-f)))
    })
    data.table::data.table(chr=chr, pos=pos, phased.hap1=h1, phased.hap2=dp - h1, tile.id=1L)
}
params <- data.frame(a=c(-2, 0.5), b=c(800, 3000), c=c(0.7, -1), d=c(4e4, 1e5))

test_that("Kalman log-likelihood equals the dense Laplace approximation (Matern kernels)", {
    h <- sim_hsnps()
    for (k in c('matern12', 'matern32', 'matern52')) {
        dense <- abmodel_logq(h, params, likelihood='tiles', kernel=k, n.threads=1)
        kal <- abmodel_logq(h, params, likelihood='kalman', kernel=k, n.threads=1)
        expect_equal(kal, dense, tolerance=1e-8)
    }
})

test_that("tiles likelihood with the Gaussian kernel is the grid search's objective", {
    h <- sim_hsnps(n=500)
    h$tile.id <- rep(1:5, each=100)
    ctx <- scan2:::abmodel_approx_ctx(x=h$pos, y=h$phased.hap1, d=h$phased.hap1 + h$phased.hap2,
        hsnp.chunksize=100)
    old <- sapply(seq_len(nrow(params)), function(i)
        scan2:::abmodel_approx_logp(params$a[i], params$b[i], params$c[i], params$d[i], ctx))
    expect_equal(abmodel_logq(h, params, likelihood='tiles', kernel='gaussian'), old, tolerance=1e-12)
})

test_that("Kalman AB estimates equal per-site estimates away from training sites", {
    h <- sim_hsnps(n=200)
    fit <- data.frame(params[1, ], kernel='matern52', stringsAsFactors=FALSE)
    sites <- data.frame(chr='22', pos=c(h$pos[10] + 7, h$pos[100] + 0.5, h$pos[150] - 3), stringsAsFactors=FALSE)
    kal <- infer_gp_kalman(sites, fit, h)
    ps <- infer_gp1(sites, fit=fit, hsnps=h, flank=1e7, max.hsnps=1000L, n.threads=1)
    expect_equal(unname(kal[, 'gp.mu']), unname(ps[, 'gp.mu']), tolerance=1e-6)
    expect_equal(unname(kal[, 'gp.sd']), unname(ps[, 'gp.sd']), tolerance=1e-6)
    # at a training site, the site's own reads are left out
    at <- infer_gp_kalman(data.frame(pos=h$pos[50]), fit, h)
    loo <- infer_gp_kalman(data.frame(pos=h$pos[50]), fit, h[-50])
    expect_equal(unname(at[1, 'gp.mu']), unname(loo[1, 'gp.mu']), tolerance=0.02)
    expect_equal(unname(at[1, 'gp.sd']), unname(loo[1, 'gp.sd']), tolerance=0.05)
})

test_that("gradient fit improves on its random screen and reports b <= d", {
    h <- sim_hsnps()
    r <- abmodel_fit_gradient(h, likelihood='kalman', kernel='matern52', n.random=8, n.best=2, n.runs=1,
        n.threads=2)
    expect_lte(r$fit$b, r$fit$d)
    expect_equal(r$fit$kernel, 'matern52')
    expect_equal(r$fit$logp, abmodel_logq(h, r$fit, 'kalman', 'matern52'), tolerance=1e-10)
    screen.best <- max(abmodel_logq(h, r$starts[, c('a', 'b', 'c', 'd')], 'kalman', 'matern52'))
    expect_gte(r$fit$logp, screen.best - 1e-8)
    # threads do not change the result
    r1 <- abmodel_fit_gradient(h, likelihood='kalman', kernel='matern52', n.random=8, n.best=2, n.runs=1,
        n.threads=1)
    expect_identical(r1$fit, r$fit)
})

test_that("gradient search sizes", {
    expect_equal(ab_gradient_search_preset('kalman', 'thorough'), c(n.random=256, n.best=5, n.runs=2))
    expect_equal(ab_gradient_search_preset('kalman', 'fast'), c(n.random=64, n.best=3, n.runs=3))
    expect_equal(ab_gradient_search_preset('tiles', 'fast'), c(n.random=256, n.best=5, n.runs=3))
    expect_equal(ab_gradient_search_preset('tiles', 'thorough'), c(n.random=256, n.best=5, n.runs=3))
    # the preset fills only what is not given: 2 runs (thorough) of 1 BFGS start
    h <- sim_hsnps()
    r <- abmodel_fit_gradient(h, likelihood='kalman', kernel='matern52', n.random=8, n.best=1, n.threads=2)
    expect_equal(nrow(r$starts), 2)
    r <- abmodel_fit_gradient(h, likelihood='kalman', kernel='matern52', search='fast', n.random=8,
        n.threads=2)
    expect_equal(nrow(r$starts), 9)
    expect_error(abmodel_fit_gradient(h, search='slow'), 'should be one of')
})

test_that("modes and refused combinations", {
    expect_equal(abmodel_mode('modern')[c('method', 'likelihood', 'kernel', 'estimator')],
        list(method='gradient_descent', likelihood='kalman', kernel='matern52', estimator='kalman'))
    expect_equal(abmodel_mode('legacy-fast')$method, 'gradient_descent')
    expect_equal(abmodel_mode('legacy')$method, 'grid_search')
    expect_error(abmodel_mode('legacy', likelihood='kalman'), 'tiles likelihood')
    expect_error(abmodel_mode('modern', kernel='gaussian'), 'Matern')
    expect_error(abmodel_mode('modern', likelihood='tiles', kernel='gaussian', estimator='kalman'), 'Matern')
    # explicit settings over the default mode, as the pipeline passes them: the
    # estimator follows the kernel unless given
    expect_equal(abmodel_mode('modern', method='grid_search', likelihood='tiles', kernel='gaussian')[
        c('method', 'likelihood', 'kernel', 'estimator')],
        list(method='grid_search', likelihood='tiles', kernel='gaussian', estimator='per_site'))
    expect_equal(abmodel_mode('legacy-fast', kernel='matern32')$estimator, 'kalman')
    expect_error(abmodel_logq(sim_hsnps(), params, 'kalman', 'gaussian'), 'Matern')
    expect_equal(abmodel_estimator(data.frame(a=1, b=1, c=1, d=1)), 'per_site')
    expect_equal(abmodel_estimator(data.frame(a=1, b=1, c=1, d=1, kernel='matern32', stringsAsFactors=FALSE)), 'kalman')
    expect_equal(abmodel_estimator(data.frame(a=1, b=1, c=1, d=1, kernel='matern32', stringsAsFactors=FALSE), 'per_site'), 'per_site')
    expect_error(abmodel_estimator(data.frame(a=1, b=1, c=1, d=1), 'kalman'), 'Matern')
})

test_that("minimal inputs", {
    h <- sim_hsnps(n=1)
    expect_true(is.finite(abmodel_logq(h, params[1, ], 'kalman', 'matern52')))
    fit <- data.frame(params[1, ], kernel='matern52', stringsAsFactors=FALSE)
    e <- infer_gp_kalman(data.frame(pos=c(h$pos + 10, h$pos)), fit, h)
    expect_equal(dim(e), c(2L, 2L))
    # the lone training site, left out: the prior
    expect_equal(unname(e[2, ]), c(0, sqrt(exp(params$a[1]) + exp(params$c[1]))), tolerance=1e-8)
    expect_equal(nrow(infer_gp_kalman(data.frame(pos=numeric(0)), fit, h)), 0L)
    # sites with no reads carry no information
    h2 <- sim_hsnps(n=3); h2$phased.hap1[2] <- 0; h2$phased.hap2[2] <- 0
    expect_true(all(is.finite(abmodel_logq(h2, params, 'kalman', 'matern32'))))
})

test_that("Kalman AB estimates of a region-restricted object use the whole chromosome", {
    ext <- function(f) system.file("extdata", f, package="scan2")
    int.tab <- ext("legacy_tiny_production_integrated_table.tab.gz")
    fits <- get(load(ext("legacy_tiny_fits.rda")))
    fits$kernel <- 'matern52'
    region <- GenomicRanges::GRanges("22:30000000-30199999")
    x <- make_scan(config.path=ext("legacy_tiny_config.yaml"), single.cell="h25", region=region)
    x <- read_integrated_table(x, path=int.tab, quiet=TRUE)
    x@ab.fits <- fits
    x <- compute_ab_estimates(x, quiet=TRUE)
    # reference: the chromosome's training hSNPs in full
    seqinfo <- x@genome.seqinfo
    hsnps <- read_training_hsnps(int.tab, sample.id="h25",
        region=GenomicRanges::GRanges("22", IRanges::IRanges(1, GenomeInfoDb::seqlengths(seqinfo)[["22"]]),
            seqinfo=seqinfo), quiet=TRUE)
    ref <- infer_gp_kalman(x@gatk[, .(pos)], fits["22", , drop=FALSE], hsnps)
    expect_equal(x@gatk$gp.mu, unname(ref[, 'gp.mu']))
    expect_equal(x@gatk$gp.sd, unname(ref[, 'gp.sd']))
})
