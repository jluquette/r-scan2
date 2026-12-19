# Allele balance (AB) model: kernels, the gradient fit (tiles or whole-chromosome Kalman likelihood) and AB
# estimation by Kalman filter. The grid fit is abmodel_fit_one_chrom(); per-site estimation is infer_gp1().

#' Allele balance model kernels, likelihoods and estimators
#'
#' The allele balance (AB) model's covariance is `exp(a) k(r; b) + exp(c) k(r; d)` for positions `r` apart,
#' with one kernel shape `k` for both components:
#'
#' * `"gaussian"`: `exp(-r^2/l^2)`, SCAN2's original kernel.
#' * `"matern12"`, `"matern32"`, `"matern52"`: Matern kernels with nu = 1/2, 3/2, 5/2; `"matern52"` is the
#'   smoothest and closest to the Gaussian. Matern kernels have heavier tails than the Gaussian.
#'
#' The model's log-likelihood can be computed two ways (`likelihood`):
#'
#' * `"tiles"`: dense Laplace approximation, independently in tiles of consecutive training SNPs (SCAN2's
#'   original approximation; any kernel).
#' * `"kalman"`: Laplace approximation on whole chromosomes by Kalman filter and smoother, in time linear in
#'   the number of SNPs. Matern kernels only: the Gaussian kernel has no exact state-space form.
#'
#' AB at candidate sites can be estimated two ways (`estimator`, option `scan2.ab.estimator`):
#'
#' * `"per_site"`: for each site, the Laplace approximation on the nearby training SNPs ([infer_gp1()]).
#' * `"kalman"`: one Kalman smoother pass per chromosome over all its training SNPs ([infer_gp_kalman()]).
#'   Matern kernels only.
#' * `"auto"` (the default): `"kalman"` for fits with a Matern kernel, `"per_site"` for the Gaussian.
#'
#' The kernel is stored with the fit (column `kernel` of the fits; fits without it are Gaussian), and AB
#' estimation always uses the fit's kernel.
#'
#' `abmodel_kernels()` lists the kernel names; `abmodel_fit_kernel()` returns a fit's kernel;
#' `abmodel_estimator()` resolves the estimator for a fit.
#'
#' @param fit A one-row data.frame of fitted parameters (a row of `ab.fits`).
#' @param estimator `"auto"`, `"kalman"` or `"per_site"`.
#' @return `abmodel_kernels()`: a character vector. `abmodel_fit_kernel()`, `abmodel_estimator()`: a string.
#' @family allele balance model: gaussian process fitting
#' @keywords internal
#' @template ai-note
#' @export
#' @examples
#' abmodel_kernels()
#' abmodel_fit_kernel(data.frame(a=-2, b=500, c=0.7, d=20000))
#' abmodel_estimator(data.frame(a=-2, b=500, c=0.7, d=20000, kernel="matern52"))
abmodel_kernels <- function() c('matern52', 'matern32', 'matern12', 'gaussian')

#' @rdname abmodel_kernels
#' @export
abmodel_fit_kernel <- function(fit) {
    k <- if (is.null(fit$kernel)) 'gaussian' else as.character(fit$kernel[1])
    if (is.na(k) || !(k %in% abmodel_kernels()))
        stop("unknown allele balance model kernel '", k, "'")
    k
}

#' @rdname abmodel_kernels
#' @export
abmodel_estimator <- function(fit, estimator=getOption('scan2.ab.estimator', 'auto')) {
    estimator <- match.arg(estimator, c('auto', 'kalman', 'per_site'))
    kernel <- abmodel_fit_kernel(fit)
    if (estimator == 'auto')
        estimator <- if (kernel == 'gaussian') 'per_site' else 'kalman'
    if (estimator == 'kalman' && kernel == 'gaussian')
        stop("Kalman AB estimation needs a Matern kernel, but the fit's kernel is gaussian")
    estimator
}

# kernel name -> the code of src/abkernel.h (2 nu for Matern kernels)
ab_kernel_code <- function(kernel) {
    kernel <- match.arg(kernel, abmodel_kernels())
    c(gaussian=0L, matern12=1L, matern32=3L, matern52=5L)[[kernel]]
}

ab_likelihood_code <- function(likelihood) {
    c(tiles=0L, kalman=1L)[[match.arg(likelihood, c('tiles', 'kalman'))]]
}

# 1 where an independent block starts: each tile (tiles) or each chromosome (kalman)
ab_blocks <- function(hsnps, likelihood) {
    n <- nrow(hsnps)
    key <- if (likelihood == 'tiles') {
        if (is.null(hsnps$tile.id)) stop("tiles likelihood: hsnps needs a tile.id column (abmodel_downsample_hsnps())")
        paste(hsnps$chr, hsnps$tile.id)
    } else {
        if (is.null(hsnps$chr)) rep('', n) else as.character(hsnps$chr)
    }
    as.integer(c(TRUE, key[-1] != key[-n]))
}


#' Approximate log-likelihood of the allele balance model, any kernel or likelihood
#'
#' The Laplace approximation of the allele balance model's log-likelihood at each parameter set, computed
#' with Newton's method from zero, by tiles or on whole chromosomes by Kalman filter (see
#' [abmodel_kernels()]).
#'
#' @param hsnps Training SNPs sorted by position with columns `pos`, `phased.hap1`, `phased.hap2`, and
#'   `tile.id` for the tiles likelihood (as [abmodel_downsample_hsnps()] gives).
#' @param params A data.frame or matrix with columns `a`, `b`, `c`, `d` (b, d in bp).
#' @param likelihood `"kalman"` or `"tiles"`.
#' @param kernel One of [abmodel_kernels()].
#' @param n.threads Number of threads.
#' @return The log-likelihood of each row of `params`.
#' @family allele balance model: gaussian process fitting
#' @keywords internal
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' hsnps <- x@gatk[training.site == TRUE & muttype == "snv"]
#' abmodel_logq(hsnps, data.frame(a=-2, b=500, c=0.7, d=20000), likelihood="kalman", kernel="matern52")
abmodel_logq <- function(hsnps, params, likelihood=c('kalman', 'tiles'), kernel='matern52',
    n.threads=scan2_threads())
{
    likelihood <- match.arg(likelihood)
    p <- as.matrix(as.data.frame(params)[, c('a', 'b', 'c', 'd')])
    storage.mode(p) <- 'double'
    .Call(C_ab_logq, as.numeric(hsnps$pos), as.numeric(hsnps$phased.hap1),
        as.numeric(hsnps$phased.hap1 + hsnps$phased.hap2), ab_blocks(hsnps, likelihood),
        ab_likelihood_code(likelihood), ab_kernel_code(kernel), p, as.integer(n.threads))
}


# Random parameter sets per run, BFGS starts per run and runs for each search size (see
# abmodel_fit_gradient). The tiles likelihood has one setting, validated against the grid search.
ab_gradient_search_preset <- function(likelihood, search) {
    if (likelihood == 'tiles') return(c(n.random=256, n.best=5, n.runs=3))
    switch(search,
        thorough=c(n.random=256, n.best=5, n.runs=2),
        fast=c(n.random=64, n.best=3, n.runs=3),
        stop("search must be 'thorough' or 'fast'"))
}


#' Fit the allele balance model by gradient descent
#'
#' Fits the allele balance model's parameters `a`, `b`, `c`, `d` by maximizing the Laplace approximation of
#' its log-likelihood with analytic (tiles) or exact finite-difference (Kalman) gradients. Each of `n.runs`
#' runs scores `n.random` random parameter sets drawn from the grid search's starting ranges, then runs a
#' BFGS from the `n.best` best of them; the best result of all runs is kept. Parameters are bounded to
#' `a`, `c` in \[-8, 3\], `b` in \[10 bp, 100 kb\] and `d` in \[10 bp, 10 Mb\].
#'
#' `abmodel_fit_gradient()` fits given training SNPs; `abmodel_fit_one_chrom_gradient()` reads one
#' chromosome's training SNPs from the integrated table first (and, for the tiles likelihood, downsamples
#' them to tiles as the grid fit does).
#'
#' With the tiles likelihood and the Gaussian kernel the objective is the grid search's. In tests, 3 runs of 256 random sets and BFGS from the best 5 reached the best known optimum on every chromosome, more often than the grid search.
#'
#' With the Kalman likelihood, `search` sets how widely each run searches for starting points.
#' `"thorough"` (the default): 2 runs of 256 random sets and BFGS from the best 5; in tests no single run missed the best known optimum. `"fast"`: 3 runs of 64 and the best
#' 3; about 28% less CPU time per chromosome (a run takes 15 s against 31 s on an average chromosome), with about 1 chromosome in 300 left below the best optimum in tests. The tiles likelihood always uses 3 runs of 256 and the best 5.
#'
#' @inheritParams abmodel_logq
#' @inheritParams abmodel_fit_one_chrom
#' @param search How widely each run searches for starting points with the Kalman likelihood:
#'   `"thorough"` or `"fast"` (see Details). Ignored with the tiles likelihood, and for each of `n.random`,
#'   `n.best`, `n.runs` that is given.
#' @param n.random,n.best Random parameter sets per run, and BFGS starts per run. `NULL`: from `search`
#'   (256 and 5 thorough, 64 and 3 fast; 256 and 5 for tiles).
#' @param n.runs Number of runs. `NULL`: from `search` (2 thorough, 3 fast; 3 for tiles).
#' @param seed Random seed of the first run (run `i` uses `seed + i - 1`); the global random number
#'   generator is not changed.
#' @param maxit Maximum BFGS iterations per start.
#' @return A list: `fit`, a one-row data.frame of `a`, `b`, `c`, `d`, `logp` (the log-likelihood with
#'   Newton from zero, as the grid search computes it), `kernel`, `likelihood` and `method`
#'   (`"gradient_descent"`); `starts`, one row per BFGS start (run, screen rank, parameters, logp); and
#'   `evaluations`, the number of likelihood evaluations.
#' @family allele balance model: gaussian process fitting
#' @keywords internal
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' hsnps <- x@gatk[training.site == TRUE & muttype == "snv"]
#' abmodel_fit_gradient(hsnps, likelihood="kalman", kernel="matern52",
#'     n.random=16, n.best=1, n.runs=1)$fit
abmodel_fit_gradient <- function(hsnps, likelihood=c('kalman', 'tiles'), kernel='matern52',
    search=c('thorough', 'fast'), n.random=NULL, n.best=NULL, n.runs=NULL, seed=1,
    n.threads=scan2_threads(), maxit=200L)
{
    likelihood <- match.arg(likelihood)
    kernel <- match.arg(kernel, abmodel_kernels())
    search <- match.arg(search)
    if (likelihood == 'kalman' && kernel == 'gaussian')
        stop('the Kalman likelihood needs a Matern kernel')
    preset <- ab_gradient_search_preset(likelihood, search)
    if (is.null(n.random)) n.random <- preset[['n.random']]
    if (is.null(n.best)) n.best <- preset[['n.best']]
    if (is.null(n.runs)) n.runs <- preset[['n.runs']]
    if (nrow(hsnps) == 0) stop('no training SNPs')
    x <- as.numeric(hsnps$pos); y <- as.numeric(hsnps$phased.hap1)
    d <- as.numeric(hsnps$phased.hap1 + hsnps$phased.hap2)
    seg <- ab_blocks(hsnps, likelihood)
    starts <- list(); nev <- 0
    for (run in seq_len(n.runs)) {
        # theta = (a, log10 b, c, log10 d) uniform in the grid search's starting ranges, b <= d
        screen <- withr::with_seed(seed + run - 1, cbind(runif(n.random, -7, 2), runif(n.random, 2, 4),
            runif(n.random, -7, 2), runif(n.random, 2, 6)))
        swap <- screen[, 2] > screen[, 4]
        screen[swap, ] <- screen[swap, c(3, 4, 1, 2)]
        r <- .Call(C_ab_fit_gradient, x, y, d, seg, ab_likelihood_code(likelihood), ab_kernel_code(kernel),
            screen, as.integer(n.best), as.integer(n.threads), as.integer(maxit))
        st <- r[[2]]
        starts[[run]] <- data.frame(run=run, screen.rank=seq_len(nrow(st)), screen.row=st[, 1],
            a=st[, 2], b=st[, 3], c=st[, 4], d=st[, 5], logp=st[, 6])
        nev <- nev + r[[3]]
    }
    starts <- do.call(rbind, starts)
    if (all(is.na(starts$logp))) stop('abmodel_fit_gradient: every start failed')
    best <- starts[which.max(starts$logp), c('a', 'b', 'c', 'd')]
    rownames(best) <- NULL
    # report the log-likelihood as the grid search defines it (Newton from zero)
    logp <- abmodel_logq(hsnps, best, likelihood=likelihood, kernel=kernel, n.threads=1)
    list(fit=data.frame(best, logp=logp, kernel=kernel, likelihood=likelihood, method='gradient_descent', stringsAsFactors=FALSE),
        starts=starts, evaluations=nev)
}

#' @rdname abmodel_fit_gradient
#' @export
abmodel_fit_one_chrom_gradient <- function(path, sc.sample, chrom, genome.seqinfo,
    likelihood=c('kalman', 'tiles'), kernel='matern52',
    hsnp.tilesize=100, n.tiles=250, hsnp.tile.downsample.seed=1,
    search=c('thorough', 'fast'), n.random=NULL, n.best=NULL, n.runs=NULL, seed=1,
    n.threads=scan2_threads())
{
    likelihood <- match.arg(likelihood)
    chrom <- as.character(chrom)
    if (!(chrom %in% seqnames(genome.seqinfo)))
        stop(paste0("invalid chromosome name '", chrom, "'\n"))
    region <- as(genome.seqinfo, 'GRanges')[chrom,]
    hsnps <- read_training_hsnps(path=path, sample.id=sc.sample, region=region)
    if (likelihood == 'tiles')
        hsnps <- abmodel_downsample_hsnps(hsnps, hsnp.tilesize=hsnp.tilesize, n.tiles=n.tiles,
            seed=hsnp.tile.downsample.seed, verbose=TRUE)
    t0 <- proc.time()
    ret <- abmodel_fit_gradient(hsnps, likelihood=likelihood, kernel=kernel, search=search,
        n.random=n.random, n.best=n.best, n.runs=n.runs, seed=seed, n.threads=n.threads)
    cat(sprintf('Chrom %s: %d training SNPs, %s likelihood, %s kernel: logp %.4f (%d evaluations, %.1f s)\n',
        chrom, nrow(hsnps), likelihood, kernel, ret$fit$logp, as.integer(ret$evaluations),
        (proc.time() - t0)[['elapsed']]))
    c(list(likelihood=likelihood, kernel=kernel, n.training.snps=nrow(hsnps),
        hsnp.tilesize=if (likelihood == 'tiles') hsnp.tilesize else NA,
        n.tiles=if (likelihood == 'tiles') n.tiles else NA), ret)
}


#' Estimate allele balance at sites by Kalman smoothing
#'
#' The Kalman counterpart of [infer_gp1()]: fits the Laplace approximation on all of a chromosome's
#' training SNPs at once and returns the posterior mean and standard deviation of the latent allele balance
#' (logit scale) at each site. A site at a training SNP's position is estimated with that SNP left out (its
#' contribution is removed from the posterior, the "cavity"; refitting without it agrees to about 1% of the
#' standard deviation). Needs a Matern kernel; the kernel is the fit's (see [abmodel_kernels()]).
#'
#' @param ssnvs Sites on one chromosome, with a column `pos` (need not be sorted or whole numbers).
#' @param fit One row of `ab.fits`: `a`, `b`, `c`, `d` and `kernel`.
#' @param hsnps The chromosome's training SNPs (`pos`, `phased.hap1`, `phased.hap2`); normally all of
#'   them, since the estimate at each site uses every SNP.
#' @return A matrix with columns `gp.mu` and `gp.sd`, one row per site.
#' @family allele balance model: gaussian process fitting
#' @keywords internal
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' hsnps <- x@gatk[training.site == TRUE & muttype == "snv"]
#' fit <- data.frame(a=-2, b=500, c=0.7, d=20000, kernel="matern52")
#' infer_gp_kalman(data.frame(pos=hsnps$pos[1:3] + 1), fit, hsnps)
infer_gp_kalman <- function(ssnvs, fit, hsnps) {
    kernel <- abmodel_fit_kernel(fit)
    if (kernel == 'gaussian')
        stop("Kalman AB estimation needs a Matern kernel, but the fit's kernel is gaussian")
    if (nrow(ssnvs) == 0)
        return(cbind(gp.mu=numeric(0), gp.sd=numeric(0)))
    hp <- as.numeric(hsnps$pos)
    q <- as.numeric(ssnvs$pos)
    qonly <- sort(unique(q[!(q %in% hp)]))
    x <- c(hp, qonly)
    y <- c(as.numeric(hsnps$phased.hap1), numeric(length(qonly)))
    d <- c(as.numeric(hsnps$phased.hap1 + hsnps$phased.hap2), numeric(length(qonly)))
    loo <- c(rep(1L, length(hp)), integer(length(qonly)))
    o <- order(x, method='radix')
    x <- x[o]
    r <- .Call(C_ab_kalman_predict, x, y[o], d[o], c(1L, integer(length(x) - 1)), ab_kernel_code(kernel),
        as.numeric(c(fit$a[1], fit$b[1], fit$c[1], fit$d[1])), loo[o])
    m <- match(q, x)
    cbind(gp.mu=r[m, 1], gp.sd=r[m, 2])
}


#' Allele balance model modes
#'
#' One switch for the allele balance model's fit and estimation options:
#'
#' | mode | `method` | `likelihood` | `kernel` | `estimator` |
#' |---|---|---|---|---|
#' | `"modern"` | `"gradient_descent"` | `"kalman"` | `"matern52"` | `"kalman"` |
#' | `"legacy-fast"` | `"gradient_descent"` | `"tiles"` | `"gaussian"` | `"per_site"` |
#' | `"legacy"` | `"grid_search"` | `"tiles"` | `"gaussian"` | `"per_site"` |
#'
#' `"legacy"` is SCAN2's original model and reproduces its output. `"legacy-fast"` reaches the same or a
#' higher likelihood than the grid search in a fraction of the time. Any of the four options can be set
#' explicitly to override the mode. Invalid combinations are refused: the Kalman likelihood and estimator
#' need a Matern kernel, and the grid search uses the tiles likelihood.
#'
#' @param mode `"modern"`, `"legacy-fast"` or `"legacy"`.
#' @param method `"gradient_descent"` or `"grid_search"`; `NULL`: the mode's.
#' @param likelihood `"kalman"` or `"tiles"`; `NULL`: the mode's.
#' @param kernel One of [abmodel_kernels()]; `NULL`: the mode's.
#' @param estimator `"kalman"` or `"per_site"`; `NULL`: the one the kernel implies
#'   (`"per_site"` for the Gaussian kernel, `"kalman"` for a Matern one), which for
#'   each mode's own kernel is the mode's estimator.
#' @return A list with elements `mode`, `method`, `likelihood`, `kernel` and `estimator`.
#' @family allele balance model: gaussian process fitting
#' @keywords internal
#' @template ai-note
#' @export
#' @examples
#' str(abmodel_mode("modern"))
#' str(abmodel_mode("legacy", method="gradient_descent"))
abmodel_mode <- function(mode=c('modern', 'legacy-fast', 'legacy'), method=NULL, likelihood=NULL,
    kernel=NULL, estimator=NULL)
{
    mode <- match.arg(mode)
    m <- switch(mode,
        modern=list(method='gradient_descent', likelihood='kalman', kernel='matern52', estimator='kalman'),
        `legacy-fast`=list(method='gradient_descent', likelihood='tiles', kernel='gaussian', estimator='per_site'),
        legacy=list(method='grid_search', likelihood='tiles', kernel='gaussian', estimator='per_site'))
    if (!is.null(method)) m$method <- match.arg(method, c('gradient_descent', 'grid_search'))
    if (!is.null(likelihood)) m$likelihood <- match.arg(likelihood, c('kalman', 'tiles'))
    if (!is.null(kernel)) m$kernel <- match.arg(kernel, abmodel_kernels())
    # unless given, the estimator follows the kernel, as option scan2.ab.estimator='auto'
    # does (each mode's own estimator is already the one its kernel implies)
    m$estimator <- if (is.null(estimator)) { if (m$kernel == 'gaussian') 'per_site' else 'kalman' }
        else match.arg(estimator, c('kalman', 'per_site'))
    if (m$method == 'grid_search' && m$likelihood == 'kalman')
        stop('the grid search uses the tiles likelihood; the Kalman likelihood needs gradient_descent')
    if (m$kernel == 'gaussian' && (m$likelihood == 'kalman' || m$estimator == 'kalman'))
        stop('the Kalman likelihood and the Kalman AB estimator need a Matern kernel, not gaussian')
    c(list(mode=mode), m)
}
