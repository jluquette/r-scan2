#' Fit the allele balance model on one chromosome
#'
#' Fits the parameters of the Gaussian process that models allele balance
#' along one chromosome of a single cell, from the phased germline het SNPs
#' (training sites) in the integrated table. This is the allele balance
#' model fitting step of the SCAN2 pipeline; the fits of all chromosomes
#' become the `ab.fits` slot of a [SCAN2][SCAN2-class] object.
#'
#' The model: at each training SNP the reads on haplotype 1 are binomial
#' with probability `1/(1 + exp(-B))`, where the latent allele balance `B`
#' along the chromosome is a Gaussian process with covariance [K_func()],
#' the sum of two squared exponential kernels with parameters `a`, `b`, `c`
#' and `d`. The parameters are fit by a refined random search: random
#' parameter sets in the current ranges are scored by an approximate
#' log-likelihood ([abmodel_refine_parameter_space()]), the ranges are
#' shrunk to those of the best sets, and this is repeated `refine.n.steps`
#' times. Training SNPs are first downsampled to `n.tiles` runs of
#' `hsnp.tilesize` consecutive SNPs ([abmodel_downsample_hsnps()]), which
#' cuts runtime more than 10-fold with very similar results.
#'
#' Only one chromosome is read at a time, which saves memory in genomes
#' with many SNPs (e.g. crossbred mice).
#'
#' @param path Path to the integrated table.
#' @param sc.sample Name of the single cell.
#' @param chrom Chromosome to fit.
#' @param genome.seqinfo The genome's [GenomeInfoDb::Seqinfo], which must
#'   contain `chrom`.
#' @param n.chunks Number of chunks of random parameter sets per step; the
#'   chunks run in parallel with [future.apply::future_lapply()].
#' @param n.logp.samples.per.chunk Number of random parameter sets per
#'   chunk.
#' @param hsnp.tilesize Number of consecutive SNPs per tile, and per block
#'   of the likelihood approximation.
#' @param n.tiles Number of tiles to keep, or `NULL` to use all training
#'   SNPs.
#' @param refine.n.steps Number of refinement steps.
#' @param refine.top.n Number of best parameter sets that set the ranges
#'   of the next step.
#' @param hsnp.tile.downsample.seed Random seed for choosing tiles.
#' @param alim,blim,clim,dlim Starting ranges of `a` and `c`, and of
#'   `log10(b)` and `log10(d)` (b and d are in base pairs).
#' @return A list of the settings (`n.chunks`, `n.logp.samples.per.chunk`,
#'   `n.tiles`, `hsnp.tilesize`, `n.steps`, `top.n`), `refine.records` (the
#'   result of [abmodel_refine_parameter_space()] at each step) and `fit`: a
#'   one-row data.frame of the best parameters `a`, `b`, `c`, `d` and their
#'   `logp`. Stops if `chrom` is not in `genome.seqinfo`.
#' @family allele balance model: gaussian process fitting
#' @keywords internal
#' @template ai-note
#' @export
#' @examples
#' if (nzchar(Sys.which("tabix"))) {
#'     x <- example_scan2()
#'     path <- system.file("extdata", "legacy_tiny_integrated_table.tab.gz", package="scan2")
#'     # Far fewer samples and steps than a real fit, to run quickly
#'     fit <- abmodel_fit_one_chrom(path, sc.sample="h25", chrom="22",
#'         genome.seqinfo=x@genome.seqinfo, n.logp.samples.per.chunk=100,
#'         n.tiles=5, refine.n.steps=2)
#'     fit$fit
#' }
abmodel_fit_one_chrom <- function(path, sc.sample, chrom, genome.seqinfo,
    n.chunks=1, n.logp.samples.per.chunk=20000,  # this default implies no parallelization
    hsnp.tilesize=100, n.tiles=250,
    refine.n.steps=4, refine.top.n=50,
    hsnp.tile.downsample.seed=1,
    alim=c(-7, 2), blim=c(2, 4), clim=c(-7, 2), dlim=c(2, 6), kernel='gaussian')
{
    kernel <- match.arg(kernel, abmodel_kernels())
    chrom <- as.character(chrom)
    if (!(chrom %in% seqnames(genome.seqinfo))) {
        stop(paste0("invalid chromosome name '", chrom, "'\n"))
    }

    # Fitting will be per-chrom, so only read one in at a time. This saves a
    # good deal of memory in some cases, e.g., crossbred mice with ~10-fold more
    # SNPs than humans.
    # GRanges interval that covers the whole chromosome
    region <- as(genome.seqinfo, 'GRanges')[chrom,]
    hsnps <- read_training_hsnps(path=path, sample.id=sc.sample, region=region)
    hsnps <- abmodel_downsample_hsnps(hsnps, hsnp.tilesize=hsnp.tilesize, n.tiles=n.tiles,
        seed=hsnp.tile.downsample.seed, verbose=TRUE)

    refine.records <- list()
    for (i in 1:refine.n.steps) {
        cat('Chrom:', chrom, 'refinement step', i, 'n.chunks', n.chunks, '\n')
            refine.record <- abmodel_refine_parameter_space(
                hsnps, n.chunks=n.chunks, n.logp.samples.per.chunk=n.logp.samples.per.chunk,
                top.n=refine.top.n, hsnp.tilesize=hsnp.tilesize,
                alim=alim, blim=blim, clim=clim, dlim=dlim, kernel=kernel)
        refine.records[[i]] <- refine.record
        alim <- refine.record$new.param.space[,'a']
        blim <- refine.record$new.param.space[,'b']
        clim <- refine.record$new.param.space[,'c']
        dlim <- refine.record$new.param.space[,'d']
    }   

    # The best parameter set (i.e., maximum likelihood based on our grid
    # search) is the first row in the logp.samples table, which is sorted
    # by logp.
    list(n.chunks=n.chunks, n.logp.samples.per.chunk=n.logp.samples.per.chunk,
        n.tiles=n.tiles, hsnp.tilesize=hsnp.tilesize,
        n.steps=refine.n.steps, top.n=refine.top.n,
        refine.records=refine.records,
        fit=abmodel_grid_fit_row(refine.records[[refine.n.steps]]$logp.samples[1,,drop=FALSE], kernel))
}

# The grid fit's row; a non-Gaussian kernel is recorded in a `kernel` column (fits without one are Gaussian,
# so Gaussian grid fits are unchanged).
abmodel_grid_fit_row <- function(row, kernel) {
    if (kernel != 'gaussian') row$kernel <- kernel
    row
}


#' Downsample training SNPs to random tiles
#'
#' Splits the training SNPs, in order, into tiles of `hsnp.tilesize`
#' consecutive SNPs and keeps `n.tiles` tiles chosen at random. Used by
#' [abmodel_fit_one_chrom()] to make fitting faster while keeping runs of
#' neighboring SNPs, which carry the information on correlation.
#'
#' @param hsnps A [data.table::data.table] of training SNPs, sorted by
#'   position.
#' @param hsnp.tilesize Number of SNPs per tile. The last tile may be
#'   shorter.
#' @param n.tiles Number of tiles to keep; all if there are fewer. `NULL`
#'   skips downsampling.
#' @param seed Random seed, for reproducible results.
#' @param verbose If `TRUE`, print the numbers of SNPs and tiles before and
#'   after.
#' @return The kept rows of `hsnps`, in order, with a column `tile.id`
#'   added. `hsnps` unchanged if `n.tiles` is `NULL`.
#' @family allele balance model: gaussian process fitting
#' @keywords internal
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' hsnps <- x@gatk[training.site == TRUE & muttype == "snv"]
#' kept <- abmodel_downsample_hsnps(hsnps, hsnp.tilesize=100, n.tiles=3)
#' table(kept$tile.id)
abmodel_downsample_hsnps <- function(hsnps, hsnp.tilesize=100, n.tiles=250, seed=1, verbose=TRUE) {
    if (is.null(n.tiles)) {
        if (verbose) cat('skipping downsampling; n.tiles=NULL\n')
        return(hsnps)
    }
    # Now subset by tiles. This is critical for compute efficiency (>10-fold
    # reduction in runtime with very similar results).
    withr::local_seed(seed)
    hsnps$tile.id <- head(rep(seq_len(nrow(hsnps)), each=hsnp.tilesize), nrow(hsnps))
    max.tile <- max(hsnps$tile.id)
    tiles.to.use <- sort(sample(max.tile, min(max.tile, n.tiles)))
    if (verbose)
        cat(sprintf("downsampling %d hSNPs (%d tiles) to %d hSNPs (%d tiles)\n",
            nrow(hsnps), max(hsnps$tile.id),
            sum(hsnps$tile.id %in% tiles.to.use), length(tiles.to.use)))
    hsnps[hsnps$tile.id %in% tiles.to.use]
}


#' One refinement step of the allele balance model fit
#'
#' Scores random parameter sets drawn from the current ranges
#' ([abmodel_sample()]) and returns them with new, narrower ranges spanning
#' the `top.n` best ([abmodel_shrink_parameter_space()]). Called repeatedly
#' by [abmodel_fit_one_chrom()].
#'
#' Each of the `n.chunks` chunks of parameter sets is drawn from its own
#' reproducible random number stream (the streams of
#' `future.apply::future_lapply(future.seed=0)`, which earlier versions
#' ran the chunks with), and the log-likelihoods of all sets are computed
#' on `scan2.threads` threads (else as many as the [future::plan()] has
#' workers). The log-likelihood is approximated in blocks of
#' `hsnp.tilesize` consecutive SNPs (see [abmodel_approx_logp()]).
#'
#' @param hsnps A [data.table::data.table] of training SNPs on one
#'   chromosome, sorted by position, with columns `pos`, `phased.hap1` and
#'   `phased.hap2`.
#' @param n.chunks Number of chunks of parameter sets.
#' @param n.logp.samples.per.chunk Number of parameter sets per chunk.
#' @param top.n Number of best sets used for the new ranges.
#' @param hsnp.tilesize Number of SNPs per block of the likelihood
#'   approximation.
#' @param alim,blim,clim,dlim Current ranges of `a`, `log10(b)`, `c` and
#'   `log10(d)`.
#' @return A list with `logp.samples`, a data.frame of all parameter sets
#'   (`a`, `b`, `c`, `d`, `logp`) sorted from best to worst, and
#'   `new.param.space`, a 2-row matrix of new ranges (see
#'   [abmodel_shrink_parameter_space()]). Prints the current ranges.
#' @family allele balance model: gaussian process fitting
#' @keywords internal
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' hsnps <- x@gatk[training.site == TRUE & muttype == "snv"]
#' step <- abmodel_refine_parameter_space(hsnps, n.logp.samples.per.chunk=50, top.n=10)
#' head(step$logp.samples, 3)
#' step$new.param.space
abmodel_refine_parameter_space <-
    function(hsnps, n.chunks=1, n.logp.samples.per.chunk=20000, top.n=50, hsnp.tilesize=100,
    alim=c(-7, 2), blim=c(2, 4), clim=c(-7, 2), dlim=c(2, 6), kernel='gaussian')
{
    # Default values for a/b/c/dlim correspond to the pre-refinment
    # parameter space usually searched.
    cat(sprintf('    param space: a=(%0.3f,%0.3f), b=(%0.3f,%0.3f), c=(%0.3f,%0.3f), d=(%0.3f,%0.3f)\n',
        alim[1], alim[2], blim[1], blim[2], clim[1], clim[2], dlim[1], dlim[2]))

    # Each chunk's parameter sets come from its own random number stream,
    # the stream future_lapply(future.seed=0) gave the chunk when chunks ran
    # in future workers; the draws are cheap. Randomness here only
    # influences what (a,b,c,d) points are chosen in the parameter space
    # window.
    params <- with_future_seed_streams(n.chunks, seed=0, function(i)
        abmodel_draw_params(n=n.logp.samples.per.chunk, alim=alim, blim=blim, clim=clim, dlim=dlim))
    # All the likelihoods at once, on scan2.threads threads
    ctx <- abmodel_approx_ctx(x=hsnps$pos, y=hsnps$phased.hap1,
        d=hsnps$phased.hap1 + hsnps$phased.hap2, hsnp.chunksize=hsnp.tilesize)
    logps <- .Call(C_abmodel_logp_many, ctx$hsnp.chunksize,
        as.matrix(rbindlist(params)), ctx$x, ctx$y, ctx$d, 50L, scan2_threads(), ab_kernel_code(kernel))
    # the table the chunks' results stacked into
    ends <- cumsum(vapply(params, nrow, integer(1)))
    logp.samples <- do.call(rbind, lapply(seq_along(params), function(i)
        cbind(params[[i]], logp=logps[(ends[i] - nrow(params[[i]]) + 1L):ends[i]])))

    # Order the samples so that the best fit is always the first row
    logp.samples <- logp.samples[order(logp.samples$logp, decreasing=TRUE),]

    new.param.space <- abmodel_shrink_parameter_space(logp.samples, top.n=top.n)
    list(logp.samples=logp.samples, new.param.space=new.param.space)
}


# The future_lapply() implementation that abmodel_refine_parameter_space()
# replaces, kept for the tests that compare the two.
abmodel_refine_parameter_space_r <-
    function(hsnps, n.chunks=1, n.logp.samples.per.chunk=20000, top.n=50, hsnp.tilesize=100,
    alim=c(-7, 2), blim=c(2, 4), clim=c(-7, 2), dlim=c(2, 6))
{
    # Default values for a/b/c/dlim correspond to the pre-refinment
    # parameter space usually searched.
    cat(sprintf('    param space: a=(%0.3f,%0.3f), b=(%0.3f,%0.3f), c=(%0.3f,%0.3f), d=(%0.3f,%0.3f)\n',
        alim[1], alim[2], blim[1], blim[2], clim[1], clim[2], dlim[1], dlim[2]))

    progressr::with_progress({
        p <- progressr::progressor(along=1:n.chunks)
        p(amount=0, class='sticky')
        logp.samples <- do.call(rbind, future.apply::future_lapply(1:n.chunks, function(i) {
            single_thread_blas(quiet=TRUE)  # forked/multisession workers do not inherit the limit
            p(amount=0)
            ctx <- abmodel_approx_ctx(x=hsnps$pos, y=hsnps$phased.hap1,
                d=hsnps$phased.hap1 + hsnps$phased.hap2,
                hsnp.chunksize=hsnp.tilesize)
            ret <- abmodel_sample(n=n.logp.samples.per.chunk,
                alim=alim, blim=blim, clim=clim, dlim=dlim,
                ctx=ctx, seed=NULL)
            p()
            ret
        }, future.seed=0))
        # Randomness here only influences what (a,b,c,d) points are chosen
        # in the parameter space window.
    })

    # Order the samples so that the best fit is always the first row
    logp.samples <- logp.samples[order(logp.samples$logp, decreasing=TRUE),]

    new.param.space <- abmodel_shrink_parameter_space(logp.samples, top.n=top.n)
    list(logp.samples=logp.samples, new.param.space=new.param.space)
}


#' New parameter ranges from the best parameter sets
#'
#' Returns the range of each allele balance model parameter among the
#' `top.n` parameter sets with the highest log-likelihood: the search space
#' of the next refinement step in [abmodel_fit_one_chrom()].
#'
#' The two kernel components of [K_func()] are interchangeable, so each set
#' is first written with `b < d` (swapping `(a, b)` with `(c, d)` where
#' needed): the first component is always the shorter-range one.
#'
#' @param logp.samples A data.frame with columns `a`, `b`, `c`, `d` and
#'   `logp`, in that order, as from [abmodel_sample()].
#' @param top.n Number of best sets to use.
#' @return A 2-row matrix with columns `a`, `b`, `c` and `d`: minimum and
#'   maximum of `a` and `c`, and of `log10(b)` and `log10(d)`.
#' @family allele balance model: gaussian process fitting
#' @keywords internal
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' hsnps <- x@gatk[training.site == TRUE & muttype == "snv"]
#' ctx <- abmodel_approx_ctx(x=hsnps$pos, y=hsnps$phased.hap1,
#'     d=hsnps$phased.hap1 + hsnps$phased.hap2)
#' samples <- abmodel_sample(n=20, ctx=ctx, seed=1)
#' abmodel_shrink_parameter_space(samples, top.n=5)
abmodel_shrink_parameter_space <- function(logp.samples, top.n=50) {
    dn <- dimnames(logp.samples)
    logp.samples <- as.matrix(logp.samples)
    # swapping columns (1,2) and (3,4) to force b < d.
    # ifelse returns a value the same shape as the first argument
    logi.mat <- matrix(rep(logp.samples[,2] < logp.samples[,4], times=5), ncol=5)
    logp.samples <- as.data.frame(ifelse(logi.mat, logp.samples, logp.samples[,c(3,4,1,2,5)]))
    dimnames(logp.samples) <- dn
    logp.samples <- logp.samples[order(logp.samples[,5], decreasing=TRUE),]

    # Use the top 'top.n' logp values to build a new parameter range
    logp.samples[,2] <- log10(logp.samples[,2])   # b and d bounds are in log10 space
    logp.samples[,4] <- log10(logp.samples[,4])
    bounds <- apply(head(logp.samples[,-5], top.n), 2, range)
    colnames(bounds) <- colnames(logp.samples)[-5]

    bounds
}


#' @rdname abmodel_approx_logp
#' @export
abmodel_approx_ctx <- function(x, y, d, hsnp.chunksize=100) {
    # Trying to avoid memory copying since these matrices can be large.
    n <- hsnp.chunksize

    # numeric() vectors are initialized to 0 by default.
    list(hsnp.chunksize=as.integer(hsnp.chunksize),
         x=x,
         y=y,
         d=d,
         U=numeric(n),
         V=numeric(n),
         B=numeric(n),
         sqrtW=numeric(n),
         K=numeric(n*n),
         A=numeric(n*n))
}

#' Approximate log-likelihood of the allele balance model
#'
#' `abmodel_approx_logp()` returns the approximate log-likelihood of the
#' training SNPs' haplotype read counts under the allele balance model with
#' parameters `a`, `b`, `c` and `d` (see [abmodel_fit_one_chrom()]). It runs
#' in compiled code. `abmodel_approx_ctx()` allocates the data and working
#' memory it needs.
#'
#' The likelihood integrates over the latent allele balance with a Laplace
#' approximation. To keep the matrices small, the SNPs are split into
#' consecutive blocks of `hsnp.chunksize` and the block log-likelihoods are
#' summed, ignoring correlation between blocks.
#'
#' The working vectors in `ctx` are overwritten in place and, after a call,
#' hold the results for the last block, including the mode of the Laplace
#' approximation in `ctx$B`. With `hsnp.chunksize` at least the number of
#' SNPs there is one block, and [alg3_2_2()] can use that mode. Use with
#' caution: because `ctx` is changed in place, copies of it share the
#' buffers.
#'
#' @param x Positions of the training SNPs, sorted.
#' @param y Read counts on haplotype 1.
#' @param hsnp.chunksize Number of SNPs per block.
#' @param a,b,c,d Model parameters (see [K_func()]). In `abmodel_approx_ctx()`,
#'   `d` is instead the total read count (depth) of each SNP.
#' @param ctx Data and working memory from `abmodel_approx_ctx()`.
#' @param max.it Maximum number of Newton iterations to find the mode.
#' @param verbose If `TRUE`, the compiled code prints details.
#' @return `abmodel_approx_logp()`: the approximate log-likelihood, a single
#'   number.
#'
#'   `abmodel_approx_ctx()`: a list of `hsnp.chunksize` (integer), `x`, `y`,
#'   `d` and zeroed working vectors `U`, `V`, `B`, `sqrtW` (length
#'   `hsnp.chunksize`) and `K`, `A` (length `hsnp.chunksize^2`).
#' @family allele balance model: gaussian process fitting
#' @keywords internal
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' hsnps <- x@gatk[training.site == TRUE & muttype == "snv"]
#' ctx <- abmodel_approx_ctx(x=hsnps$pos, y=hsnps$phased.hap1,
#'     d=hsnps$phased.hap1 + hsnps$phased.hap2, hsnp.chunksize=100)
#' fit <- x@ab.fits
#' abmodel_approx_logp(a=fit$a, b=fit$b, c=fit$c, d=fit$d, ctx=ctx)
abmodel_approx_logp <- function(a, b, c, d, ctx,
    max.it=50L, verbose=FALSE, kernel='gaussian') {
    # ctx is the set of working memory space allocated above
    # IMPORTANT: the main return of this C function is the approximate
    # logp. However, the buffers U, V, B, sqrtW, K and A all contain
    # information about the LAST BLOCK of the Laplace approximation.
    # This means that calling this function with hsnp.chunksize=length(x)
    # (or y or d) returns, among other things, the mode of the Laplace
    # approx.
    # USE THIS WITH CAUTION!
    result <- .Call(C_laplace_approx_chunk_cpu,
        ctx$hsnp.chunksize, c(a, b, c, d),
        ctx$x, ctx$y, ctx$d, as.integer(length(ctx$x)),
        ctx$U, ctx$V, ctx$B, ctx$sqrtW,
        ctx$K, ctx$A,
        max.it, verbose, ab_kernel_code(kernel),
        PACKAGE="scan2")
    return(result)
}

# n random parameter sets from the given ranges, drawn in this order: all
# a, then all b, c and d (b and d uniform on the log10 scale).
abmodel_draw_params <- function(n, alim, blim, clim, dlim) {
    data.frame(a=runif(n, min=alim[1], max=alim[2]),
        b=10^runif(n, min=blim[1], max=blim[2]),
        c=runif(n, min=clim[1], max=clim[2]),
        d=10^runif(n, min=dlim[1], max=dlim[2]))
}

#' Score random allele balance model parameters
#'
#' Draws `n` random parameter sets and computes the approximate
#' log-likelihood of each with [abmodel_approx_logp()]. `a` and `c` are
#' uniform in their ranges; `b` and `d` are log-uniform (their ranges are
#' given in log10 base pairs).
#'
#' @param n Number of parameter sets.
#' @param alim,blim,clim,dlim Ranges of `a`, `log10(b)`, `c` and
#'   `log10(d)`.
#' @param ctx Data and working memory from [abmodel_approx_ctx()].
#' @param seed Random seed, or `NULL` to leave the random number generator
#'   alone; then the caller must make the seed reproducible and different
#'   between parallel chunks.
#' @param max.it Maximum number of Newton iterations per likelihood.
#' @param verbose Passed to [abmodel_approx_logp()].
#' @return A data.frame with `n` rows and columns `a`, `b`, `c`, `d` and
#'   `logp`, unsorted.
#' @family allele balance model: gaussian process fitting
#' @keywords internal
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' hsnps <- x@gatk[training.site == TRUE & muttype == "snv"]
#' ctx <- abmodel_approx_ctx(x=hsnps$pos, y=hsnps$phased.hap1,
#'     d=hsnps$phased.hap1 + hsnps$phased.hap2)
#' abmodel_sample(n=5, ctx=ctx, seed=1)
abmodel_sample <- function(n=1000, alim=c(-7,2), blim=c(2,4), clim=c(-7,2), dlim=c(2,6),
    ctx, seed=0, max.it=50, verbose=FALSE) {

    if (!is.null(seed)) {
        withr::local_seed(seed)
    }
    max.it <- as.integer(max.it)

    params <- abmodel_draw_params(n=n, alim=alim, blim=blim, clim=clim, dlim=dlim)

    logps <- mapply(abmodel_approx_logp, a=params$a, b=params$b, c=params$c, d=params$d,
        MoreArgs=list(ctx=ctx, max.it=max.it, verbose=verbose))

    return(cbind(params, logp=logps))
}


# must match the kernel function in src/libscantk/src/laplace.c

#' Covariance function of the allele balance model
#'
#' The covariance between the latent allele balance at positions `x` and
#' `y`: the sum of two squared exponential kernels,
#' `exp(a - (x - y)^2 / b^2) + exp(c - (x - y)^2 / d^2)`. `exp(a)` and
#' `exp(c)` are the variances of the two components and `b` and `d` (in base
#' pairs) their length scales.
#'
#' It matches the kernel in the compiled fitting code.
#'
#' @param x,y Positions (vectors are recycled).
#' @param a,b,c,d Model parameters, as in the `ab.fits` slot of a
#'   [SCAN2][SCAN2-class] object.
#' @return A numeric vector of covariances.
#' @family allele balance model: gaussian process fitting
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' fit <- x@ab.fits
#' # Covariance with a site at 0, from 0 to 50 kb away
#' d <- seq(0, 50000, by=1000)
#' plot(d, K_func(d, 0, fit$a, fit$b, fit$c, fit$d), type="l",
#'     xlab="distance (bp)", ylab="covariance")
K_func <- function(x, y, a, b, c, d) exp(a - (x - y)^2 / b^2) + exp(c - (x-y)^2 / d^2)

#' Predict the allele balance at new positions
#'
#' Given the Laplace approximation fitted at the training SNPs, returns the
#' approximate Gaussian distribution of the latent allele balance at the new
#' positions `Xnew`: its mean and covariance. It follows Rasmussen and
#' Williams (2006), *Gaussian Processes for Machine Learning*, which avoids
#' inverting the covariance matrix. Used by [infer_gp_block()].
#'
#' Call [abmodel_approx_logp()] on `ctx` first, with one block covering all
#' SNPs, so that `ctx$B` holds the mode. The logistic function is computed in
#' a numerically safer form that cannot overflow, though it still rounds to
#' 0 or 1 at extreme values.
#'
#' @param a,b,c,d Model parameters (see [K_func()]).
#' @param ctx Data and working memory from [abmodel_approx_ctx()], after
#'   [abmodel_approx_logp()].
#' @param Xnew Positions at which to predict.
#' @return A list with `mean`, a one-column matrix of means, and `cov`, the
#'   covariance matrix, on the logit scale (allele balance is
#'   `1/(1 + exp(-mean))`). Stops if any value is `NA`.
#' @family allele balance model: gaussian process fitting
#' @keywords internal
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' fit <- x@ab.fits
#' hsnps <- x@gatk[training.site == TRUE & muttype == "snv"][1:150]
#' ctx <- abmodel_approx_ctx(x=hsnps$pos, y=hsnps$phased.hap1,
#'     d=hsnps$phased.hap1 + hsnps$phased.hap2, hsnp.chunksize=nrow(hsnps))
#' abmodel_approx_logp(fit$a, fit$b, fit$c, fit$d, ctx)
#' alg3_2_2(fit$a, fit$b, fit$c, fit$d, ctx, Xnew=hsnps$pos[75] + c(-500, 500))
alg3_2_2 <- function(a, b, c, d, ctx, Xnew) {
    # (Using my notation): this conditional distribution is B|Y,X,D.
    # Approximated by the Laplace method, B|Y,X,D ~ MVN(mode, covmat).
    # mode is the maximizer of the nonapproximate distn and
    # covmat=(K + W^-1)^-1, where W is the Hessian of log p(Y|B).
    mode <- ctx$B[seq_along(ctx$x)]
    # this is stored in ctx, but I'm not sure that the C code creates
    # a matrix in the format R expects.
    K <- outer(ctx$x, ctx$x, K_func, a=a, b=b, c=c, d=d)
    covK <- outer(ctx$x, Xnew, K_func, a=a, b=b, c=c, d=d)

    # The sigmoid function s(x) = e(x)/(1+e(x)) is not numerically stable for
    # large positive x; in VERY rare circumstances (only once in 600 single
    # cells), this can lean to an overflow (=Infinity in R), which will trigger
    # the stop() at the end of this function.
    #
    # A safer s(x) exploits the identity e^x/1+e^x = 1/1+e^-x.  For large x,
    # the latter formulation easily gets e^-x = 0 while the former will overflow
    # with Inf/1+Inf.  safe.s uses the first form of the sigmoid function
    # when x<0 and the second form when x>0.  I would implement this, but I'm not
    # sure what to do in the next line where we have e^x/(1+e^x)^2.
    #
    # note this is only "safer", not really safe.  it underflows around x=-746
    # and becomes numerically 1 (i.e., up to R's "==" precision) at x=37.
    # However, it never returns +/- Inf.
    safer_s <- function(x) ifelse(x <= 0, exp(x)/(1+exp(x)), 1/(1+exp(-x)))

    # Infer the GP at some new positions Xnew
    # ( Y - d...) is del log p(Y|B=mode)
    #mean.new <- t(covK) %*% (ctx$y - ctx$d * exp(mode) / (1 + exp(mode)))
    mean.new <- t(covK) %*% (ctx$y - ctx$d * safer_s(mode))


    # s2(x) = e^x / (1+e^x)^2 has the same stability issue as s(x).
    # decompose this into two s(x) functions via:
    #
    # e^x / (1+e^x)^2 = e^x/(1+e^x) * 1/(1+e^x)
    #                   = s(x) * 1/(1+e^x)
    #                   = s(x) * s(-x)          since 1/(1+e^x) = e^-x/(1+e^-x) = s(-x)
    #
    # as noted above, this is only "safer" in that it is finite, but it
    # underflows (becomes numerically 0) when safe.s(x) does (x=-746).

    # v satisfies: v^T v = k(X_sSNV, X)^T (K + W^-1)^-1 k(X_sSNV, X)
    #W <- ctx$d * exp(mode) / (1 + exp(mode))^2
    W <- ctx$d * safer_s(mode) * safer_s(-mode)
    sqrtW <- sqrt(W)
    L <- t(chol(diag(length(ctx$x)) + outer(sqrtW, sqrtW) * K))
    v <- forwardsolve(L, outer(sqrtW, rep(1, ncol(covK))) * covK)

    cov.new <- outer(Xnew, Xnew, K_func, a=a, b=b, c=c, d=d) - t(v) %*% v
    if (anyNA(mean.new) || anyNA(cov.new))
        stop("NA values predicted")

    list(mean=mean.new, cov=cov.new)
}

# form a large enough block around the set of variants "vars",
# infer the Laplace-approximate distribution of B|Y at the training
# sites within the block, then infer the same approximate distribution
# on B*|Y*, the balances at the candidate variant sites.
# returns the mean and variance of the GP at the candidate sites.
    # WARNING: THIS IS ONLY GUARANTEED TO WORK WHEN ssnvs IS A SINGLE ROW
#' @rdname infer_gp1
#' @export
infer_gp_block <- function(ssnvs, fit, hsnps, ctx, flank=1e5, max.hsnps=150, verbose=FALSE) {
    a <- fit$a
    b <- fit$b
    c <- fit$c
    dparam <- fit$d

    # make a window of [ssnv position - flank, ssnv position + flank]
    # then trim it down to a maximum of max.hsnps in each direction.
    # Remember that ctx has already been allocated assuming its window
    # will be no larger than 2*max hsnps.
    # WARNING: THIS IS ONLY GUARANTEED TO WORK WHEN ssnvs IS A SINGLE ROW
    # the reason is there is  no way to bound the 'middle' term here for
    # an arbitrary list of positions.
    middle <- 0
    right <- findInterval(range(ssnvs$pos)[2], hsnps$pos)
    down <- findInterval(range(ssnvs$pos)[2] + flank, hsnps$pos)
    middle <- down
    down <- min(down, right + max.hsnps)
    left <- findInterval(range(ssnvs$pos)[1], hsnps$pos)
    up <- findInterval(range(ssnvs$pos)[1] - flank, hsnps$pos)
    middle <- middle - up + 1
    up <- max(up, left - max.hsnps)
    window <- c(up, down)

    d <- hsnps[max(window[1], 1):min(window[2], nrow(hsnps)),]
    if (verbose) {
        print(middle)
        print(window)
        cat(sprintf("infer_gp_block: window=%d-%d, %d nearby hets\n",
            min(d$pos), max(d$pos), nrow(d)))
        cat("positions:")
        print(ssnvs$pos)
    }

    # approx. distn of B|Y at the training sites
    ctx$x <- d$pos
    ctx$y <- d$phased.hap1
    ctx$d <- d$phased.hap1 + d$phased.hap2
    abmodel_approx_logp(a=a, b=b, c=c, d=dparam, ctx=ctx)

    # insert the position of the variant to be tested
    z2 <- alg3_2_2(a=a, b=b, c=c, d=dparam, ctx=ctx, Xnew=ssnvs$pos)
    data.frame(gp.mu=z2$mean, gp.sd=sqrt(diag(z2$cov)))
}


#' @rdname infer_gp1
#' @export
infer_gp <- function(ssnvs, fit, hsnps, chunk=2500, flank=1e5, max.hsnps=150,
    verbose=FALSE, spikein=FALSE) {
    # Update: 3/24/2020: now allows inference at a single hSNP by leaving the
    # hSNP out of the fitting set.
    # "chunks" here are NOT the 250 hSNP blocks used in parameter fitting.
    #
    # spikein - if set to TRUE, then ssnvs is expected to be a subset of hsnps.
    #           for each spikein snp, AB is estimated by temporarily leaving
    #           the single hsnp out of the training set.
    #           WARNING: spikein is only meant to be used with chunk=1!

    if (verbose) cat(sprintf("mode=%s\n", ifelse(spikein, 'spikein', 'somatic')))
    if (spikein) {
        if (chunk != 1)
            stop("infer_gp: can only run in spikein mode with chunk=1\n")
        ssnv.is.hsnp <- ssnvs$pos %in% hsnps$pos
        cat("infer_gp: building ssnvs <-> hsnps map\n")
        hsnp.map <- sapply(seq_len(nrow(ssnvs)), function(i) {
            if (!ssnv.is.hsnp[i]) NA
            else which(hsnps$pos == ssnvs$pos[i])
        })
        #if (length(hsnp.map) != nrow(ssnvs))
            #stop(sprintf("For spike-in mode, 'ssnvs' (%d rows) must be a subset of 'hsnps' (%d rows), but only %d hsnps are in ssnvs", nrow(ssnvs), nrow(hsnps), length(hsnp.map)))
        #ssnvs <- hsnps[ssnvs,,drop=FALSE]
        cat(sprintf("infer_gp: performing %d leave-1-out hSNP AB estimations\n", nrow(ssnvs)))  
    }

    nchunks <- ceiling(nrow(ssnvs)/chunk)

    ctx <- abmodel_approx_ctx(c(), c(), c(), hsnp.chunksize=2*max.hsnps + 10)
    do.call(rbind, lapply(1:nchunks, function(i) {
        if (i %% 100 == 0)
            cat(sprintf("infer_gp: progress: finished %d of %d sites (%0.1f%%)\n",
                i, nchunks, 100*i/nchunks))
        start <- 1 + (i-1)*chunk
        stop <- min(i*chunk, nrow(ssnvs))
        h <- hsnps
        if (spikein) {
            if (ssnv.is.hsnp[i])
                # ssnv i is hsnp hsnp.map[i], so remove it from the training set
                h <- hsnps[-hsnp.map[i],]
        }
        infer_gp_block(ssnvs[start:stop,,drop=FALSE],
            fit, h,
            ctx=ctx, flank=flank, max.hsnps=max.hsnps,
            verbose=verbose)
    }))
}



#' Estimate allele balance at candidate sites
#'
#' Estimates the local allele balance at each site from the nearby training
#' SNPs and the fitted allele balance model. `infer_gp1()` is the form used
#' by the SCAN2 pipeline (through
#' [compute_ab_given_sites_and_training_data()]). `infer_gp()` is an older
#' form that processes sites in chunks; `infer_gp_block()` estimates one
#' site.
#'
#' For each site, the training SNPs within `flank` bases, at most
#' `max.hsnps` on each side, are used: the Laplace approximation is fitted to
#' them ([abmodel_approx_logp()]) and the allele balance predicted at the
#' site ([alg3_2_2()]). SNPs farther away carry essentially no information
#' after whole-genome amplification, and small windows keep the matrix
#' operations fast.
#'
#' A site that is itself a training SNP is estimated with that SNP left out
#' (leave-one-out), so that germline SNPs can be scored like somatic
#' candidates, e.g. to estimate sensitivity. `infer_gp1()` always does this;
#' `infer_gp()` only with `spikein=TRUE`, which needs `chunk=1`.
#' `infer_gp_block()` is only guaranteed to be correct for a single site.
#'
#' @param ssnvs A data.frame of sites on one chromosome with a column `pos`.
#' @param fit The model parameters for that chromosome: a one-row
#'   data.frame with columns `a`, `b`, `c` and `d`, e.g. a row of the
#'   `ab.fits` slot of a [SCAN2][SCAN2-class] object.
#' @param hsnps Training SNPs on the same chromosome, sorted by position,
#'   with columns `pos`, `phased.hap1` and `phased.hap2`.
#' @param ctx Working memory from [abmodel_approx_ctx()] with
#'   `hsnp.chunksize` at least `2*max.hsnps + 1`.
#' @param chunk Number of sites per chunk.
#' @param flank Maximum distance of the training SNPs used, in base pairs.
#' @param max.hsnps Maximum number of training SNPs used on each side.
#' @param verbose If `TRUE`, report progress (`infer_gp()` only).
#' @param n.threads Number of threads `infer_gp1()` uses (default: option
#'   `scan2.threads`, else 1). Results do not depend on it. Keep BLAS
#'   single-threaded (e.g. `OPENBLAS_NUM_THREADS=1`) when using several.
#' @param spikein If `TRUE`, leave out sites that are training SNPs.
#' @return The mean `gp.mu` and standard deviation `gp.sd` of the latent
#'   allele balance at each site, on the logit scale: the allele balance is
#'   `1/(1 + exp(-gp.mu))`. `infer_gp1()` returns a matrix with one row per
#'   site; `infer_gp()` and `infer_gp_block()` return a data.frame.
#' @family allele balance model: gaussian process fitting
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' hsnps <- x@gatk[training.site == TRUE & muttype == "snv"]
#' sites <- x@gatk[somatic.candidate == TRUE & muttype == "snv"][1:3, .(chr, pos)]
#' infer_gp1(sites, fit=x@ab.fits, hsnps=hsnps)
#' infer_gp(sites, fit=x@ab.fits, hsnps=hsnps, chunk=1)
#' infer_gp_block(sites[1], fit=x@ab.fits, hsnps=hsnps,
#'     ctx=abmodel_approx_ctx(c(), c(), c(), hsnp.chunksize=310))
#' # A training SNP is estimated without itself
#' infer_gp1(hsnps[100], fit=x@ab.fits, hsnps=hsnps)
infer_gp1 <- function(ssnvs, fit, hsnps, flank=1e5, max.hsnps=150,
    verbose=FALSE, n.threads=getOption('scan2.threads', 1L))
{
    # Compiled and threaded (libscantk: src/libscantk/src/infer_gp.c); gives results identical to
    # infer_gp1_r(), the R implementation run with single-threaded BLAS (as
    # the pipeline runs it), for any number of threads. Its own BLAS calls
    # are always single-threaded.
    if (nrow(ssnvs) == 0 || nrow(hsnps) == 0)
        return(infer_gp1_r(ssnvs=ssnvs, fit=fit, hsnps=hsnps, flank=flank,
            max.hsnps=max.hsnps, verbose=verbose))
    ret <- .Call(C_infer_gp_sites, as.numeric(ssnvs$pos), as.integer(hsnps$pos),
        as.integer(hsnps$phased.hap1), as.integer(hsnps$phased.hap2),
        as.numeric(c(fit$a, fit$b, fit$c, fit$d)), as.numeric(flank),
        as.integer(max.hsnps), 50L, as.integer(n.threads), ab_kernel_code(abmodel_fit_kernel(fit)),
        PACKAGE="scan2")
    colnames(ret) <- c('gp.mu', 'gp.sd')
    ret
}

# The R implementation of infer_gp1(), kept as the reference that the
# compiled version must match exactly.
infer_gp1_r <- function(ssnvs, fit, hsnps, flank=1e5, max.hsnps=150,
    verbose=FALSE)
{
    # special case of infer_gp with chunksize=1 and without any assumptions
    # about ssnvs and hsnps overlapping
    #
    # There are several reasons to use chunksize=1.
    # 1. Most importantly, when hSNPs are included in sSNVs (i.e., to use the
    #    leave-one-out strategy), they must be handled one at a time.  It would
    #    be incorrect to simultaneously score any somatic candidates with an
    #    hSNP left out (because of lost information) and it would also be
    #    incorrect to simultaneously score any other hSNPs.
    # 2. Compute efficiency. infer_gp_block requires matrix inversion, which is
    #    >O(n^2), so it is beneficial to make each matrix as small as possible
    #    without sacrificing accuracy.
    ssnv.is.hsnp <- ssnvs$pos %in% hsnps$pos
    if (verbose) {
        cat(sprintf("infer_gp: %d/%d loci scheduled for AB estimation are training hSNPs\n",
            sum(ssnv.is.hsnp), nrow(ssnvs)))
        cat("infer_gp: using leave-1-out strategy for AB estimation at hSNPs\n")
    }

    if (verbose) cat("infer_gp: building ssnvs <-> hsnps map\n")
    hsnp.map <- sapply(seq_len(nrow(ssnvs)), function(i) {
        if (!ssnv.is.hsnp[i]) NA
        else which(hsnps$pos == ssnvs$pos[i])
    })


    progressr::with_progress({
        p <- progressr::progressor(along=1:(nrow(ssnvs)/100))
        ctx <- abmodel_approx_ctx(c(), c(), c(), hsnp.chunksize=2*max.hsnps + 10)
        ret <- sapply(seq_len(nrow(ssnvs)), function(i) {
            h <- hsnps
            if (ssnv.is.hsnp[i])
                # ssnv i is hsnp hsnp.map[i], so remove it from the training set
                h <- hsnps[-hsnp.map[i],]
            # returns (gp.mu, gp.sd) when chunk=1
            ret <- infer_gp_block(ssnvs[i,,drop=FALSE], fit, h,
                    ctx=ctx, flank=flank, max.hsnps=max.hsnps, verbose=FALSE)
            if (i %% 100 == 1) p()
            c(gp.mu=ret$gp.mu, gp.sd=ret$gp.sd)
        })
    }, enable=verbose)
    t(ret)
}
