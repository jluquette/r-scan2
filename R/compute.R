#' Distance from each mutation to the nearest other mutation
#'
#' Adds a column `nearest` to a table of mutations: the distance in base
#' pairs to the closest other mutation on the same chromosome (and, by
#' default, in the same sample). Useful for finding clustered mutations.
#' A faster data.table counterpart of [find_nearest_germline()].
#'
#' @param muts A [data.table::data.table] with columns `chr` and `pos`, and
#'   `sample` if `by.sample=TRUE`. Modified by reference; need not be sorted.
#' @param by.sample If `TRUE`, only compare mutations of the same sample.
#' @return `muts`, invisibly, with the numeric column `nearest` added. It is
#'   `Inf` for a mutation alone on its chromosome (or sample).
#' @family allele balance model: estimates at candidate sites
#' @template ai-note
#' @export
#' @examples
#' muts <- data.table::data.table(sample=c("a", "a", "a", "b"), chr="1",
#'     pos=c(1000L, 100L, 150L, 120L))
#' compute_nearest(muts)
#' muts
#' compute_nearest(muts, by.sample=FALSE)
#' muts
compute_nearest <- function(muts, by.sample=TRUE) {
    # XXX: Similar to find_nearest_germline, should choose one to keep and delete other.
    # This version is likely better (faster, less memory use) since it's totally
    # handled by data.table.
    if (by.sample) {
        muts[order(pos), nearest := pmin(c(Inf, diff(pos)), c(diff(pos), Inf)), by=.(sample, chr)]
    } else {
        muts[order(pos), nearest := pmin(c(Inf, diff(pos)), c(diff(pos), Inf)), by=.(chr)]
    }
}


#' @rdname get_training_sites_for_abmodel
#' @export
get_training_sites_for_abmodel_by_range <- function(region, integrated.table.path,
    single.cell.id, flanks.to.try=10^(5:8), quiet=FALSE)
{
    # when using MDA or PTA single cell WGA, there is
    # essentially no useful AB information in hSNPs > 100kb away, but perhaps this
    # won't be the case in future amplification technologies.
    #
    # N.B. hg38 added some contigs that are far away from the 1000 genomes population
    # phasing panel. we used to only use flank=100kb, but in hg38 this sometimes leads
    # to 0 extended training hSNPs and ultimately a failure in infer_gp().
    # Genome-wide AB model estimation for spatial sensitivity covers the whole genome.
    # The short arms of acrocentric chromosomes (e.g., chr22) are so large (16MB) that
    # 10MB extensions are also sometimes necessary.
    for (flank in flanks.to.try) {
        if (!quiet) cat('Importing extended hSNP training data from', integrated.table.path,
                        'with flank size =', flank, '\n')

        # trim() always generates a warning for first and last regions on a chromosome
        # because adding/subtracting flank goes outside of the chromosome boundaries.
        extended.range <- GenomicRanges::trim(
            GenomicRanges::GRanges(seqnames=seqnames(region)[1],
                ranges=IRanges(start=start(region)-flank, end=end(region)+flank),
                seqinfo=seqinfo(region)))

        extended.training.hsnps <- read_training_hsnps(integrated.table.path,
            sample.id=single.cell.id, region=extended.range, quiet=quiet)
        if (!quiet)
            cat(sprintf("hSNP training sites: %d, flank size: %d\n",
                nrow(extended.training.hsnps), as.integer(flank)))
        # there needs to be >1 training hSNPs or else the leave-one-out method
        # will produce NA AB values at the training hSNP (when it's left out)
        if (nrow(extended.training.hsnps) > 1)
            break
    }
    return(extended.training.hsnps)
}


#' Training SNPs for allele balance estimation
#'
#' Returns the germline training SNPs that [compute_ab_estimates()] uses to
#' estimate allele balance at the sites of a [SCAN2][SCAN2-class] object.
#' For an object covering a chunk of the genome (`region` given), SNPs
#' around the chunk are read from the integrated table so that sites near
#' the chunk's edges have training SNPs on both sides.
#' `get_training_sites_for_abmodel_by_range()` does that reading.
#'
#' The flanks in `flanks.to.try` (100 kb, 1, 10 and 100 Mb by default) are
#' tried in turn, and the first that gives at least 2 training SNPs is
#' used; leave-one-out estimates at a training SNP need another SNP. After
#' whole-genome amplification there is essentially no allele balance
#' information in SNPs more than 100 kb away, but some regions (hg38
#' contigs far from the phasing panel, the large short arms of acrocentric
#' chromosomes) have no training SNPs that close.
#'
#' @param object A [SCAN2][SCAN2-class] object with its `gatk` table.
#' @param region A [GenomicRanges::GRanges] with a single interval, or
#'   `NULL` to take the training SNPs from `object`'s table.
#' @param integrated.table.path,seqinfo Path to the integrated table and the
#'   genome's Seqinfo. `seqinfo` is not used.
#' @param single.cell.id Name of the single cell.
#' @param flanks.to.try Flank sizes to try, in base pairs, in order.
#' @param quiet If `FALSE`, report each attempt.
#' @return A [data.table::data.table] of training SNPs (SNVs with
#'   `training.site == TRUE`) with the single cell's read counts, `dp`, `af`,
#'   `phased.hap1` and `phased.hap2` (see [read_training_hsnps()]).
#'   `get_training_sites_for_abmodel_by_range()` returns what it found with
#'   the largest flank if no flank gives 2 SNPs;
#'   `get_training_sites_for_abmodel()` then stops, unless the object has no
#'   sites at all.
#' @family allele balance model: estimates at candidate sites
#' @keywords internal
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' nrow(get_training_sites_for_abmodel(x, region=NULL))
#' if (nzchar(Sys.which("tabix"))) {
#'     path <- system.file("extdata", "legacy_tiny_integrated_table.tab.gz", package="scan2")
#'     region <- GenomicRanges::GRanges("22", IRanges::IRanges(30500000, 30600000),
#'         seqinfo=x@genome.seqinfo)
#'     hsnps <- get_training_sites_for_abmodel_by_range(region, path,
#'         single.cell.id="h25", quiet=TRUE)
#'     range(hsnps$pos)   # 100 kb flanks added
#' }
get_training_sites_for_abmodel <- function(object, region,
    integrated.table.path=object@integrated.table.path,
    quiet=FALSE)
{
    # if this is a chunked object, extend hSNPs up/downstream so that full info is available at edges
    if (!is.null(region)) {
        flanks.to.try <- 10^(5:8)
        training.hsnps <- get_training_sites_for_abmodel_by_range(region=region,
            integrated.table.path=integrated.table.path, single.cell.id=object@single.cell,
            flanks.to.try=flanks.to.try, quiet=quiet)

        # nrow(object@gatk) > 0: don't give up in heterochromatic arms of, e.g., chr13
        # where there are neither hSNPs nor somatic candidates.
        if (nrow(training.hsnps) < 2 && nrow(object@gatk) > 0) {
            stop(sprintf("%d hSNPs found within %d bp of %s:%d-%d, need at least 2; giving up",
                nrow(training.hsnps), max(flanks.to.try),
                seqnames(region)[1], start(region)[1], end(region)[1]))
        }
    } else {
        training.hsnps <- object@gatk[training.site == TRUE & muttype == 'snv']
    }

    training.hsnps
}



#' Estimate allele balance at sites from training SNPs
#'
#' Estimates the local allele balance at each site with [infer_gp1()],
#' using each chromosome's fitted model parameters. Used by
#' [compute_ab_estimates()] and the spatial sensitivity steps.
#'
#' The model is fit separately per chromosome, so sites are processed one
#' chromosome at a time. Sites that are training SNPs are estimated with
#' themselves left out.
#'
#' @param sites A data.frame of sites with columns `chr` and `pos`,
#'   sorted by position within each chromosome.
#' @param training.hsnps Training SNPs (see
#'   [get_training_sites_for_abmodel()]).
#' @param ab.fits Model parameters: a data.frame with columns `a`, `b`,
#'   `c` and `d` and one row per chromosome, named by chromosome (the
#'   `ab.fits` slot of a [SCAN2][SCAN2-class] object).
#' @param quiet If `FALSE`, report progress and timings.
#' @param estimator `"auto"`, `"kalman"` or `"per_site"` (see [abmodel_kernels()]). The Kalman estimator
#'   uses all of `training.hsnps` on each chromosome, so pass the whole chromosome's training SNPs.
#' @return A [data.table::data.table] with columns `gp.mu` and `gp.sd`, one
#'   row per site (see [infer_gp1()]); an empty data.frame with those
#'   columns if there are no sites.
#' @family allele balance model: estimates at candidate sites
#' @keywords internal
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' sites <- x@gatk[somatic.candidate == TRUE][1:5, .(chr, pos)]
#' compute_ab_given_sites_and_training_data(sites,
#'     training.hsnps=get_training_sites_for_abmodel(x, region=NULL),
#'     ab.fits=x@ab.fits, quiet=TRUE)
compute_ab_given_sites_and_training_data <- function(sites, training.hsnps, ab.fits, quiet=FALSE,
    estimator=getOption('scan2.ab.estimator', 'auto'))
{
    # Splitting by chromosome is not for parallelization; the AB model
    # is fit separately for each chromosome and thus applies different
    # parameter estimates.
    chroms <- unique(sites$chr)
    do_work <- function(chrom, sites, ab.fit, hsnps) {
        if (!quiet)
            cat(sprintf("inferring AB for %d sites on %s:%d-%d\n", 
                nrow(sites), chrom, as.integer(min(sites$pos)), as.integer(max(sites$pos))))
        time.elapsed <- system.time(z <- if (abmodel_estimator(ab.fit, estimator) == 'kalman') {
            infer_gp_kalman(ssnvs=sites, fit=ab.fit, hsnps=hsnps)
        } else {
            infer_gp1(ssnvs=sites, fit=ab.fit, hsnps=hsnps, flank=1e5, verbose=!quiet)
        })
        if (!quiet) print(time.elapsed)
        # z is a matrix
        as.data.table(z)
    }
    if (length(chroms) == 1) {
        # slightly more efficient for real use cases with chunked computation
        ab <- do_work(chrom=chroms, sites=sites,
            ab.fit=ab.fits[chroms,,drop=FALSE],
            hsnps=training.hsnps[training.hsnps$chr == chroms,])
    } else if (length(chroms) > 1) {
        # each chromosome's sites, with that chromosome's hSNPs and model;
        # the results are put back in the order of `sites`
        by.chrom <- lapply(chroms, function(chrom) {
            idx <- which(sites$chr == chrom)
            list(idx=idx, ab=do_work(chrom=chrom, sites=sites[idx,],
                ab.fit=ab.fits[chrom,,drop=FALSE],
                hsnps=training.hsnps[training.hsnps$chr == chrom,]))
        })
        ab <- do.call(rbind, lapply(by.chrom, `[[`, 'ab'))
        ab <- ab[order(unlist(lapply(by.chrom, `[[`, 'idx'))),]
    } else {
        ab <- NULL   # no sites
    }

    # Chunks are sometimes empty. Add dummy columns so that rbind() doesn't
    # fail when stiching together results from many chunks.
    if (is.null(ab)) {
        data.frame(gp.mu=numeric(0), gp.sd=numeric(0))
    } else {
        ab
    }
}


# AB estimates for the sites of many tiles, reading each chromosome's training
# hSNPs once instead of once per tile.
#
# Each tile's sites get exactly the hSNPs that the tile's own read gets in
# get_training_sites_for_abmodel(): the training SNVs in the tile plus the
# first flank in `flanks.to.try` that gives more than one, clipped to the
# chromosome. Both reads are sorted by (chr, pos, refnt, altnt), so that set
# is a contiguous slice of the chromosome's hSNP table, and the estimates are
# identical to computing tile by tile (the chunk-edge effect included).
#
# sites: chr, pos, in any order (each tile's sites are estimated together,
# in the order given, as the tile's own object holds them); every site must
# lie in exactly one tile. tiles:
# non-overlapping GRanges with seqlengths. Returns a data.table with gp.mu and
# gp.sd, one row per site.
compute_ab_estimates_by_tile <- function(sites, tiles, integrated.table.path,
    single.cell.id, ab.fits, flanks.to.try=10^(5:8), quiet=FALSE,
    estimator=getOption('scan2.ab.estimator', 'auto'))
{
    n <- nrow(sites)
    gp.mu <- rep(NA_real_, n)
    gp.sd <- rep(NA_real_, n)
    done <- logical(n)
    seqlens <- GenomeInfoDb::seqlengths(tiles)
    for (chrom in unique(sites$chr)) {
        site.idx <- which(sites$chr == chrom)
        pos <- sites$pos[site.idx]
        chrom.len <- seqlens[[chrom]]
        if (is.na(chrom.len))
            stop('compute_ab_estimates_by_tile: no length for chromosome ', chrom)
        hsnps <- read_training_hsnps(integrated.table.path, sample.id=single.cell.id,
            region=GenomicRanges::GRanges(chrom, IRanges::IRanges(1, chrom.len),
                seqinfo=GenomeInfoDb::seqinfo(tiles)),
            quiet=quiet)
        hpos <- hsnps$pos
        if (abmodel_estimator(ab.fits[chrom,,drop=FALSE], estimator) == 'kalman') {
            # one Kalman smoother pass over the whole chromosome: no tiles, no flanks
            if (nrow(hsnps) < 2)
                stop(sprintf("%d training hSNPs on chromosome %s, need at least 2", nrow(hsnps), chrom))
            ab <- compute_ab_given_sites_and_training_data(sites=sites[site.idx,],
                training.hsnps=hsnps, ab.fits=ab.fits, quiet=quiet, estimator='kalman')
            gp.mu[site.idx] <- ab$gp.mu
            gp.sd[site.idx] <- ab$gp.sd
            done[site.idx] <- TRUE
            next
        }
        chrom.tiles <- tiles[as.character(GenomicRanges::seqnames(tiles)) == chrom]
        chrom.tiles <- chrom.tiles[order(GenomicRanges::start(chrom.tiles))]
        for (i in seq_along(chrom.tiles)) {
            ts <- GenomicRanges::start(chrom.tiles)[i]
            te <- GenomicRanges::end(chrom.tiles)[i]
            in.tile <- site.idx[pos >= ts & pos <= te]
            if (length(in.tile) == 0)
                next
            # get_training_sites_for_abmodel_by_range(): the first flank
            # giving more than one hSNP, the range clipped as trim() does
            for (flank in flanks.to.try) {
                lo <- max(1, ts - flank)
                hi <- min(chrom.len, te + flank)
                first <- findInterval(lo - 1, hpos) + 1
                last <- findInterval(hi, hpos)
                if (last - first + 1 > 1)
                    break
            }
            n.hsnps <- max(0, last - first + 1)
            if (n.hsnps < 2) {
                stop(sprintf("%d hSNPs found within %d bp of %s:%d-%d, need at least 2; giving up",
                    n.hsnps, max(flanks.to.try), chrom, ts, te))
            }
            ab <- compute_ab_given_sites_and_training_data(sites=sites[in.tile,],
                training.hsnps=hsnps[first:last,], ab.fits=ab.fits, quiet=quiet)
            gp.mu[in.tile] <- ab$gp.mu
            gp.sd[in.tile] <- ab$gp.sd
            done[in.tile] <- TRUE
        }
    }
    if (!all(done))
        stop('compute_ab_estimates_by_tile: ', sum(!done), ' sites are not in any tile')
    data.table(gp.mu=gp.mu, gp.sd=gp.sd)
}



#' Correlation of read-count VAFs after binomial sampling
#'
#' A rough simulation of how sampling reads lowers the correlation between
#' the VAFs of two SNPs: correlated pairs of latent normal values are
#' transformed to allele balances in `[0, 1]`, reads are drawn binomially
#' at the given depth, and the correlation of the observed VAFs is
#' returned. [approx_abmodel_covariance()] inverts it to estimate the latent
#' correlation from observed VAFs. For diagnostics only: it is not an
#' accurate model of real data.
#'
#' The result is random; `n.samples=1e4` is still a little noisy,
#' especially at low depth.
#'
#' @param cor Correlation of the latent normal values.
#' @param depth Read depth at both SNPs.
#' @param n.samples Number of simulated SNP pairs.
#' @return The correlation of the simulated VAFs, a single number.
#' @family allele balance model: estimates at candidate sites
#' @keywords internal
#' @template ai-note
#' @export
#' @examples
#' set.seed(1)
#' binomial_effect_on_correlation(0.8, depth=10)
#' binomial_effect_on_correlation(0.8, depth=100)
binomial_effect_on_correlation <- function(cor, depth, n.samples=1e4) {
    # latent variable in normal space
    # Note to self: mvnfast doesn't improve
    L <- MASS::mvrnorm(n=n.samples, mu=c(0,0), Sigma=matrix(c(1,cor,cor,1),nrow=2))
    # Transform into [0,1] space
    B <- 1/(1+exp(-L))
    # Draw discrete counts from N=depth using prob=B
    N <- apply(B, 2, function(col) rbinom(n=length(col), size=depth, prob=col))

    cor(N/depth)[1,2]
}


#' Empirical correlation of allele balance between neighboring SNPs
#'
#' A model-free check of the allele balance model: the correlation between
#' the phased VAFs of adjacent training SNPs, by the distance between them.
#' Used by the allele balance model diagnostics, which compare it with the
#' fitted covariance ([K_func()]).
#'
#' Pairs of adjacent training SNPs are binned by distance. In each bin the
#' observed VAF correlation is computed (`NA` with fewer than 3 complete
#' pairs, and limited to `[-0.99, 0.99]`). Read sampling lowers observed
#' correlations, so `corrected.cor` estimates the latent correlation by
#' inverting [binomial_effect_on_correlation()] at the bin's mean depth of
#' the first SNP of each pair. The correction is simulated, so results vary
#' slightly between runs; it is slow-ish (a few seconds) because each
#' distinct depth is simulated. Very narrow bins with few pairs can make it
#' fail.
#'
#' @param object A [SCAN2][SCAN2-class] object with its `gatk` table.
#' @param bin.breaks Distance breaks of the bins, in base pairs.
#' @return A [data.table::data.table] with one row per chromosome and bin:
#'   `bin`, `chr`, `n.pairs`, `n.complete.pairs`, `bin.min`, `bin.max`,
#'   `mean.dist`, `max.dist`, `observed.cor`, `mean.dp` and
#'   `corrected.cor`.
#' @family allele balance model: estimates at candidate sites
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' set.seed(1)
#' cors <- approx_abmodel_covariance(x)
#' print(cors)
approx_abmodel_covariance <- function(object, bin.breaks=10^(0:5)) {
    # CAUTION: this function can fail if bin.breaks creates very
    # small bins (in which there are few or no hSNP pairs).
    # Create a much smaller data.table (~50 Mb for humans) so copying won't be problematic
    tiny.gatk <- object@gatk[training.site == TRUE & muttype == 'snv', .(chr, pos, phased.dp=phased.hap1 + phased.hap2, phased.af=phased.hap1/(phased.hap1 + phased.hap2))]
    setkey(tiny.gatk, chr)   # make chr==this.chr filters fast

    ret <- rbindlist(lapply(object@gatk[,chr[1],by=chr]$chr, function(this.chr) {
        # "Join" (just put side-by-side) tiny.gatk[1:n-1,] and tiny.gatk[2:n,]
        z <- tiny.gatk[chr == this.chr]
        # dist is the distance between
        # them and (phased.af.x, phased.af.y) are the allele frequencies of hSNP i
        # and its upstream neighbor hSNP i+1.
        z <- cbind(z[-nrow(z), .(chr.x=chr, pos.x=pos, phased.dp.x=phased.dp, phased.af.x=phased.af)],
                   z[-1,       .(chr.y=chr, pos.y=pos, phased.dp.y=phased.dp, phased.af.y=phased.af)])
        z[, dist := pos.y - pos.x]

        # bin the adjacent hSNPs by the distance between them
        z[, bin := cut(dist, breaks=bin.breaks, ordered_result=TRUE)]
        z[, bin.min := bin.breaks[as.integer(bin)]]
        z[, bin.max := bin.breaks[as.integer(bin)+1]]
    
        # use=na.or.complete is identical to use=complete.obs, except if there
        # are no observations (like on a female chrY), NA is returned instead
        # of throwing an error.
        ret <- z[!is.na(bin), .(chr=this.chr,
                         n.pairs=nrow(.SD),       # how many hSNP pairs in total?
                         # how many hSNP pairs have non-NA AFs?
                         n.complete.pairs=sum(!is.na(phased.af.x) & !is.na(phased.af.y)), 
                         bin.min=bin.min[1],      # bin.min/max just correspond to bin.breaks
                         bin.max=bin.max[1],
                         mean.dist=mean(dist),
                         max.dist=max(dist),
                         observed.cor=cor(phased.af.x, phased.af.y, use='na.or.complete'),
                         # mean.dp is used to infer the latent correlation after binomial
                         # sampling error.  a proper model would account for the distinct
                         # depths at each of the hSNP locations, but since this function
                         # only serves as a diagnostic, we use a less correct (but still
                         # useful) model that only considers depth of the first hSNP in
                         # each pair.
                         mean.dp=as.integer(mean(phased.dp.x))), by=bin][order(bin)]

        # pmin/pmax: avoid cor=1 or -1 because the binomial sampling correction can fail
        # mask correlation calculations (with NA) when only 1 or 2 observations exist.
        ret[, observed.cor := pmax(-0.99, pmin(0.99, ifelse(n.complete.pairs < 3, NA, observed.cor)))]
    }))

    # None of the below changes from chromosome to chromomsome
    # get a rough inverse function of (observed correlation, dp) -> (underlying correlation, dp)
    all.dps <- unique(as.integer(ret$mean.dp))
    inverse.fns.by.depth <- setNames(lapply(all.dps, function(depth) {
        if (depth == 0)
            return(function(x) NA)
        # use a linear interpolation on the approximate relationship between
        # sampling correlation (on the latent variable) and observed correlation (after binomial sampling)
        sampling.cor <- seq(-0.99, 0.99, length.out=50)
        interp.points <- sapply(sampling.cor, binomial_effect_on_correlation, depth=depth)
        # rule=2: when observations are outside of the observed range, returns the boundary value
        approxfun(x=interp.points, y=sampling.cor, rule=2)  # returns a function
    }), as.character(all.dps))

    # data.table complains about recursive indexing if i try to do this in a := statement
    corrected.cor <- sapply(seq_len(nrow(ret)), function(i) inverse.fns.by.depth[[as.character(ret$mean.dp[i])]](ret$observed.cor[i]))
    ret[, corrected.cor := corrected.cor]

    ret
}


# probability distribution of seeing y variant reads at a site with
# depth d with the estimate (gp.mu, gp.sd) of the local AB. model is
#     Y|p ~ Bin(d, 1/(1+exp(-b))),    b ~ N(gp.mu, gp.sd)
# the marginal distribution of Y (# variant reads) requires integrating
# over b, which has no closed form solution. we approximate it using
# gauss-hermite quadrature. increasing the number of nodes in ghd
# increases accuracy.
# 'factor' allows changing the relationship of ab -> af
# NOTE: for many calls, is best for the caller to compute ghd once
# and supply it to successive calls.
#
# IMPORTANT!! recomputing this in the function increases runtime
# by approximately 5-fold! Setting this as a global constant is critical!
# XXX: ..but it would be nice if users could change it.
ghd = fastGHQuad::gaussHermiteData(128)

#' Probability of the number of alt reads given an allele balance estimate
#'
#' The probability of seeing `ys` alt reads out of `d` at a site whose
#' allele balance is uncertain: the reads are binomial with probability
#' `1/(factor*(1 + exp(-b)))`, and the logit allele balance `b` is normal
#' with mean `gp.mu` and standard deviation `gp.sd` (from [infer_gp1()]).
#' [mut_model_tables()] uses it for the mutation and artifact models.
#'
#' The integral over `b` has no closed form; it is computed by
#' Gauss-Hermite quadrature with 128 nodes ([fastGHQuad::ghQuad()]).
#'
#' @param ys Numbers of alt reads.
#' @param d Depth.
#' @param gp.mu,gp.sd Mean and standard deviation of the logit allele
#'   balance.
#' @param factor Divides the VAF: 1 for a mutation on one haplotype, 2 or 4
#'   for the artifact models.
#' @return A numeric vector of probabilities, one per element of `ys`.
#' @family mutation models and fdr
#' @template ai-note
#' @export
#' @examples
#' p <- dreads(0:10, d=10, gp.mu=0, gp.sd=0.5)
#' round(p, 3)
#' sum(p)
dreads <- function(ys, d, gp.mu, gp.sd, factor=1) { #, ghd=gaussHermiteData(128)) {
    sapply(ys, function(y)
        ghQuad(function(x) {
                # ghQuad requires the weight function on x to be exp(-x^2)
                # (which is NOT a standard normal)
                b <- sqrt(2)*gp.sd*x + gp.mu
                exp(dbinom(y, size=d, prob=1/(factor*(1+exp(-b))), log=TRUE) - log(pi)/2)
            }, ghd
        )
    )
}

#' Read count distributions under the mutation and artifact models
#'
#' For a site with depth `dp`, returns the probability of each number of
#' alt reads (0 to `dp`) under the three SCAN2 models (see [dreads()]).
#'
#' The models are:
#'
#' * `mut`: a true mutation on the haplotype with allele balance
#'   `1/(1 + exp(-gp.mu))`, so its VAF follows the allele balance.
#' * `pre`: an amplification artifact arising early (the "lysis" or
#'   pre-amplification artifact), with VAF about half the allele balance of
#'   either haplotype.
#' * `mda`: an artifact arising during MDA amplification, with VAF about a
#'   quarter of the allele balance of either haplotype.
#'
#' The artifact models average over the two haplotypes (`gp.mu` and
#' `-gp.mu`), so they are symmetric in the sign of `gp.mu`. The mutation
#' model is not: `gp.mu` should already be matched to the site's VAF (above
#' or below 0.5), as the pipeline does.
#'
#' @param dp Depth at the site.
#' @param gp.mu,gp.sd Mean and standard deviation of the logit allele
#'   balance.
#' @return A data.frame with `dp + 1` rows and columns `dps` (number of alt
#'   reads), `mut`, `pre` and `mda` (probabilities; each column sums to 1).
#' @family mutation models and fdr
#' @template ai-note
#' @export
#' @examples
#' tb <- mut_model_tables(dp=10, gp.mu=0.3, gp.sd=0.5)
#' round(tb, 3)
#' matplot(tb$dps, tb[, -1], type="l", lty=1, xlab="alt reads", ylab="probability")
mut_model_tables <- function(dp, gp.mu, gp.sd) {
    # IMPORTANT: both of the artifact models are symmetric w.r.t. gp.mu
    # (i.e., -gp.mu and +gp.mu will give the same p-values).
    # However, the true mutation model assumes that gp.mu
    # has already been matched to the VAF (by #alt reads) of the somatic
    # candidate, so it is not symmetric.
    dps=0:dp
    mut=dreads(dps, d=dp, gp.mu=gp.mu, gp.sd=gp.sd)
    pre1=dreads(dps, d=dp, gp.mu=gp.mu, gp.sd=gp.sd, factor=2)
    pre2=dreads(dps, d=dp, gp.mu=-gp.mu, gp.sd=gp.sd, factor=2)
    pre <- (pre1 + pre2)/2
    mda1=dreads(dps, d=dp, gp.mu=gp.mu, gp.sd=gp.sd, factor=4)
    mda2=dreads(dps, d=dp, gp.mu=-gp.mu, gp.sd=gp.sd, factor=4)
    mda <- (mda1 + mda2)/2
    data.frame(dps=dps, mut=mut, pre=pre, mda=mda)
}

#' Model p-values and power at each site
#'
#' For each site, tests its alt read count against the mutation and
#' artifact models of [mut_model_tables()]. Used by [compute_models()].
#'
#' The models are not unimodal, so "as or more extreme" means "as or less
#' probable". For each artifact model, the p-value (alpha, the chance of
#' calling an artifact) is the total probability, under the artifact model,
#' of read counts no more probable than the one observed; beta (the power,
#' the chance of calling a true mutation) is the probability of the same read
#' counts under the mutation model. Together with the expected numbers of
#' artifacts `N_A` and true mutations `N_T`, these give the false discovery
#' rate `alpha N_A / (alpha N_A + beta N_T)`.
#'
#' `abc.pv` is the same p-value under the mutation model: a small value
#' means the read count is inconsistent with the local allele balance (the
#' allele balance consistency test). Computing the model tables is the most
#' expensive part of genotyping.
#'
#' @param altreads,dp Alt read count and depth at each site.
#' @param gp.mu,gp.sd Allele balance estimate at each site (see
#'   [infer_gp1()]), with `gp.mu` matched to the site's VAF (negative if the
#'   VAF is below 0.5).
#' @param verbose If `TRUE`, show a progress bar (only for sites computed in
#'   R: those with missing or out-of-range values).
#' @param n.threads Number of threads (default: option `scan2.threads`,
#'   else 1). Results do not depend on it.
#' @return A data.frame with one row per site and columns `abc.pv`,
#'   `lysis.pv`, `lysis.beta`, `mda.pv` and `mda.beta`.
#' @family mutation models and fdr
#' @keywords internal
#' @template ai-note
#' @export
#' @examples
#' compute_pvs_and_betas(altreads=c(5, 1, 3), dp=c(10, 20, 12),
#'     gp.mu=c(0, 0.5, -1), gp.sd=c(0.5, 0.5, 1), verbose=FALSE)
compute_pvs_and_betas <- function(altreads, dp, gp.mu, gp.sd, verbose=TRUE,
    n.threads=getOption('scan2.threads', 1L)) {
    # Compiled and threaded (libscantk: src/libscantk/src/mut_models.c), identical to
    # compute_pvs_and_betas_r(). Sites with missing or out-of-range values,
    # and any whose result is not finite, are computed by the R version so
    # that NA handling is exactly R's.
    cols <- c('abc.pv', 'lysis.pv', 'lysis.beta', 'mda.pv', 'mda.beta')
    n <- length(dp)
    if (n == 0)
        return(compute_pvs_and_betas_r(altreads, dp, gp.mu, gp.sd, verbose=verbose))
    altreads <- rep_len(as.numeric(altreads), n)
    gp.mu <- rep_len(as.numeric(gp.mu), n)
    gp.sd <- rep_len(as.numeric(gp.sd), n)
    dp <- as.numeric(dp)
    todo <- !is.na(dp) & !is.na(altreads) & is.finite(gp.mu) & is.finite(gp.sd) &
        dp >= 0 & dp == round(dp) & altreads >= 0 & altreads <= dp &
        altreads == round(altreads) & dp < .Machine$integer.max
    z <- .Call(C_mut_model_pvs, altreads, dp, gp.mu, gp.sd, todo,
        ghd$x, ghd$w, as.integer(n.threads), PACKAGE="scan2")
    vals <- z[[1]]
    redo <- which(!todo | z[[2]])
    if (length(redo) > 0)
        vals[redo,] <- as.matrix(compute_pvs_and_betas_r(altreads[redo], dp[redo],
            gp.mu[redo], gp.sd[redo], verbose=FALSE))
    colnames(vals) <- cols
    as.data.frame(vals)
}

# The R implementation of compute_pvs_and_betas(), kept as the reference
# that the compiled version must match exactly.
compute_pvs_and_betas_r <- function(altreads, dp, gp.mu, gp.sd, verbose=TRUE) {
    # How to determine an alpha cutoff for calling:
    # To determine a good calling threshold, we want to know how
    # various p-value cutoffs map to false discovery rates (FDRs).
    # For example, if our set of candidate SNVs is 99% artifacts,
    # then an alpha cutoff of 0.05 would produce an FDR of at
    # least 5:1 (~5% of all candidates would be called, 99% of
    # which are artifacts; and we don't know how many of the
    # remaining true mutations would be called, but it must be
    # less than 1% of all candidates). The same 0.05 cutoff would
    # perform very differently on a set of candidate mutations
    # that is only 1% artifact.
    #
    # N_T and N_A are estimates for the relative rates of true
    # mutations and artifacts, respectively, and were calculated
    # by comparing VAF distributions between hSNPs and SNV
    # candidates.
    #
    # N.B.:
    # Since these distributions are not unimodal, we define "more
    # significant" as any event with lower probability.
    progressr::with_progress({
        p <- progressr::progressor(along=1:(length(dp)/100))
        pab <- mapply(function(altreads, dp, gp.mu, gp.sd, idx) {
            # Step1: compute dreads for all relevant models:
            # These dreads() calls are the most expensive part of genotyping
            tb <- mut_model_tables(dp, gp.mu, gp.sd)

            # Step 2: compute model p-values (=alpha) and power to
            # differentiate artifacts from true mutations (=beta) for the
            # two artifact models.
            abc.pv <- sum(tb$mut[tb$mut <= tb$mut[altreads + 1]])
            lysis.pv <- sum(tb$pre[tb$pre <= tb$pre[altreads + 1]])
            lysis.beta <- sum(tb$mut[tb$pre <= tb$pre[altreads + 1]])
            mda.pv <- sum(tb$mda[tb$mda <= tb$mda[altreads + 1]])
            mda.beta <- sum(tb$mut[tb$mda <= tb$mda[altreads + 1]])

            if (idx %% 100 == 1) p()
            c(abc.pv, lysis.pv, lysis.beta, mda.pv, mda.beta)
        }, altreads, dp, gp.mu, gp.sd, seq_along(dp))
    }, enable=verbose)

    rownames(pab) <- c('abc.pv', 'lysis.pv', 'lysis.beta', 'mda.pv', 'mda.beta')

    as.data.frame(t(pab))
}


#' Count allele frequencies in equal-width bins
#'
#' Counts VAFs in `bins` equal-width bins over `[0, 1]`. Bins are closed on
#' the right, `(0, 1/bins]`, `(1/bins, 2/bins]` and so on, and a VAF of 0
#' goes in the first bin. Used by [fcontrol()].
#'
#' @param afs Numeric vector of VAFs in `[0, 1]`.
#' @param bins Number of bins.
#' @return An integer vector of `bins` counts, named by the bin midpoints.
#' @family mutation models and fdr
#' @keywords internal
#' @template ai-note
#' @export
#' @examples
#' bin_afs(c(0, 0.04, 0.05, 0.5, 0.51, 1), bins=4)
bin_afs <- function(afs, bins=20) {
    sq <- seq(0, 1, 1/bins)
    x <- findInterval(afs, sq, left.open=TRUE)
    # af=0 will be assigned to bin 0 because intervals are (.,.]
    x[x==0] <- 1
    tx <- tabulate(x, nbins=bins)
    names(tx) <- apply(cbind(sq[-length(sq)], sq[-1]), 1, mean)
    tx
}

#' Bounds on the number of true mutations among candidates
#'
#' A heuristic estimate of how many of the somatic candidates in a depth
#' class can be true mutations, from their VAF distribution. True
#' mutations should have VAFs distributed like germline het SNPs, so a
#' number of true mutations `N` is plausible if `N` VAFs drawn from the
#' germline distribution usually fit under the candidates' VAF histogram in
#' every bin. Used by [fcontrol()].
#'
#' For each `N` from 1 to 100, and `n.subpops` values from 101 to `max.s`,
#' 1000 multinomial draws are simulated and the fraction that fit is
#' recorded. The minimum is the largest `N` that fits in at least
#' `1 - (1 - rough.interval)/2` of draws, and the maximum the largest that
#' fits in at least `(1 - rough.interval)/2`. This is not a confidence
#' interval. The result is random: set a seed for reproducible results.
#'
#' This is the burden among candidates (the callable burden), not a
#' genome-wide estimate; see [compute_mutburden()] for that.
#'
#' @param fc A list with `g`, germline VAF bin counts, and `s`, candidate
#'   VAF bin counts (see [bin_afs()]).
#' @param max.s Largest number of true mutations considered (exclusive).
#' @param n.subpops Number of values above 100 tried.
#' @param rough.interval Width of the rough interval.
#' @return A named numeric vector: `min` and `max` numbers of true mutations.
#'   0 if no number fits (e.g. the germline and candidate VAFs do not
#'   overlap).
#' @family mutation models and fdr
#' @keywords internal
#' @template ai-note
#' @export
#' @examples
#' set.seed(1)
#' g <- c(1, 5, 20, 40, 20, 5, 1) * 10   # germline VAFs: centered on 0.5
#' s <- c(30, 20, 10, 8, 4, 1, 0)       # candidates: mostly low VAF artifacts
#' estimate_somatic_burden(list(g=g, s=s), max.s=sum(s), n.subpops=10)
estimate_somatic_burden <- function(fc, max.s=5000, n.subpops=10, rough.interval=0.99) {
    # WARNING! this is the *callable somatic burden*. if you want an
    # estimate of the total somatic burden genome-wide, there is
    # another function for that provides a better estimate!

    # determine how often a sample of N somatic mutations from the
    # proper het distribution (germlines) "fits" inside the somatic
    # candidate distribution.
    # always try nmut=1-100
    srange <- c(1:100, seq(101, max.s, length.out=n.subpops))
    srange <- srange[srange < max.s]
    # For each N, the fraction of 1000 samples rmultinom(1000, N, prob=g)
    # that fit under s in every AF bin. Compiled (src/fdr_prior.c), with R's
    # own multinomial sampler and random number generator, so the draws are
    # those of the R version (estimate_somatic_burden_r()); rmultinom()
    # takes N as an integer, truncating it.
    fraction.embedded <- .Call(C_fdr_prior_fraction_embedded, as.double(fc$g), as.double(fc$s),
        as.integer(srange), 1000L)
    # max(c(0,... in some cases, there will be no absolutely no overlap
    # between hSNP VAFs and somatic VAFs, leading to fraction.embedded=0
    # for all N.  In this case, return 0 and let the caller decide what
    # to do.
    min.burden <- max(c(0, srange[fraction.embedded >= 1 - (1 -
        rough.interval)/2]))
    max.burden <- max(c(0, srange[fraction.embedded >= (1 - rough.interval)/2]))
    c(min=min.burden, max=max.burden)
}


# The R version that estimate_somatic_burden() replaces, kept for the tests
# that compare the two (and for sim()'s diagnostic plot).
estimate_somatic_burden_r <- function(fc, max.s=5000, n.subpops=10, rough.interval=0.99) {
    # WARNING! this is the *callable somatic burden*. if you want an
    # estimate of the total somatic burden genome-wide, there is
    # another function for that provides a better estimate!
    sim <- function(n.muts, g, s, n.samples=1000, diagnose=FALSE) {
        samples <- rmultinom(n=n.samples, size=n.muts, prob=g)
        n.pass <- .colSums(samples <= s, m=length(g), n=n.samples)
        if (diagnose) {
            boxplot(t(samples))
            lines(s, lwd=2, col=2)
        }
        # if the random mutations fit underneath the germline curve at
        # every AF bin, then the .colSums() above will equal the number
        # of AF bins (which is length(g)).
	    ret <- sum(n.pass == length(g))/length(n.pass)
	    #gc()   # XXX: it is waaay too slow to gc() on every simulation
	    ret
    }

    # determine how often a sample of N somatic mutations from the
    # proper het distribution (germlines) "fits" inside the somatic
    # candidate distribution.
    # always try nmut=1-100
    srange <- c(1:100, seq(101, max.s, length.out=n.subpops))
    srange <- srange[srange < max.s]
    fraction.embedded <- sapply(srange, sim, g=fc$g, s=fc$s)
    # max(c(0,... in some cases, there will be no absolutely no overlap
    # between hSNP VAFs and somatic VAFs, leading to fraction.embedded=0
    # for all N.  In this case, return 0 and let the caller decide what
    # to do.
    min.burden <- max(c(0, srange[fraction.embedded >= 1 - (1 -
        rough.interval)/2]))
    max.burden <- max(c(0, srange[fraction.embedded >= (1 - rough.interval)/2]))
    c(min=min.burden, max=max.burden)
}

#' Expected true mutations and artifacts by VAF in one depth class
#'
#' Estimates the population part of the FDR for candidates of one depth:
#' bounds on the number of true mutations among the candidates
#' ([estimate_somatic_burden()]) and, for each bound, the expected numbers
#' of true mutations (`nt`) and artifacts (`na`) in each VAF bin. Used by
#' [compute_fdr_prior_data_for_candidates()].
#'
#' True mutations are spread over the VAF bins like the germline het SNPs;
#' artifacts are the remaining candidates. Both are at least `eps`, so that
#' the FDR is never exactly 0; the value is arbitrary.
#'
#' @param germ.df,som.df Data.frames of germline het SNPs and somatic
#'   candidates with columns `af` and `dp`. Germline VAFs of 0 and `NA` VAFs
#'   are dropped.
#' @param bins Number of VAF bins.
#' @param rough.interval Passed to [estimate_somatic_burden()].
#' @param eps Minimum of `nt` and `na`.
#' @param quiet If `FALSE`, print the depth and the bounds.
#' @return A list with `est.somatic.burden` (`min` and `max`), `binmids`
#'   (VAF bin midpoints), `g` and `s` (germline and candidate counts per
#'   bin) and `pops`: a list with elements `min` and `max`, each a matrix
#'   with columns `nt` and `na` and one row per bin. If there are no germline
#'   SNPs, the burden is `c(0, 0)` and `pops` is `NULL`.
#' @family mutation models and fdr
#' @keywords internal
#' @template ai-note
#' @export
#' @examples
#' set.seed(1)
#' germ <- data.frame(dp=20, af=rbinom(2000, 20, 0.5) / 20)
#' som <- data.frame(dp=20, af=c(rbinom(100, 20, 0.5), rbinom(400, 20, 0.1)) / 20)
#' fc <- fcontrol(germ, som, bins=10)
#' fc$est.somatic.burden
#' fc$pops$max
fcontrol <- function(germ.df, som.df, bins=20, rough.interval=0.99, eps=0.1, quiet=FALSE) {
    germ.afs <- germ.df$af[!is.na(germ.df$af) & germ.df$af > 0]
    som.afs <- som.df$af[!is.na(som.df$af)]
    g <- bin_afs(germ.afs, bins=bins)  # counts, not probabilities
    s <- bin_afs(som.afs, bins=bins)

    # when fcontrol is used on small candidate sets (i.e., when controlling
    # for depth), there may be several 0 bins in s.
    #    g <- g*1*(s > 0)
    # XXX: i don't like this. it doesn't quite match the principle, but
    # rather addresses a limitation of the heuristic method.

    if (length(s) == 0 || all(g == 0))
        return(list(est.somatic.burden=c(0, 0),
             binmids=as.numeric(names(g)),
             g=g, s=s, pops=NULL))

    # returns (lower, upper) bound estimates
    approx.ns <- estimate_somatic_burden(fc=list(g=g, s=s),
        max.s=sum(s), n.subpops=min(sum(s), 100),
        rough.interval=rough.interval)

    if (!quiet) {
        cat(sprintf("fcontrol: dp=%d, max.s=%d (%d), n.subpops=%d, min=%d, max=%d\n",
            germ.df$dp[1], nrow(som.df), sum(s), min(nrow(som.df),100),
            as.integer(approx.ns[1]), as.integer(approx.ns[2])))
    }
    pops <- lapply(approx.ns, function(n) {
        #        nt <- pmax(n*(g/sum(g))*1*(s > 0), 0.1)
        nt <- pmax(n*(g/sum(g)), eps)
        # ensure na > 0, since FDR would be 0 for any alpha for na=0
        # XXX: the value 0.1 is totally arbitrary and might need to be
        # more carefully thought out.
        na <- pmax(s - nt, eps)
        cbind(nt=nt, na=na)
    })

    return(list(est.somatic.burden=approx.ns,
         binmids=as.numeric(names(g)),
         g=g, s=s, pops=pops))
}


# fcontrol() with the R simulations, for compute_fdr_prior_data_for_candidates_r().
fcontrol_r <- function(germ.df, som.df, bins=20, rough.interval=0.99, eps=0.1, quiet=FALSE) {
    germ.afs <- germ.df$af[!is.na(germ.df$af) & germ.df$af > 0]
    som.afs <- som.df$af[!is.na(som.df$af)]
    g <- bin_afs(germ.afs, bins=bins)  # counts, not probabilities
    s <- bin_afs(som.afs, bins=bins)

    # when fcontrol is used on small candidate sets (i.e., when controlling
    # for depth), there may be several 0 bins in s.
    #    g <- g*1*(s > 0)
    # XXX: i don't like this. it doesn't quite match the principle, but
    # rather addresses a limitation of the heuristic method.

    if (length(s) == 0 || all(g == 0))
        return(list(est.somatic.burden=c(0, 0),
             binmids=as.numeric(names(g)),
             g=g, s=s, pops=NULL))

    # returns (lower, upper) bound estimates
    approx.ns <- estimate_somatic_burden_r(fc=list(g=g, s=s),
        max.s=sum(s), n.subpops=min(sum(s), 100),
        rough.interval=rough.interval)

    if (!quiet) {
        cat(sprintf("fcontrol: dp=%d, max.s=%d (%d), n.subpops=%d, min=%d, max=%d\n",
            germ.df$dp[1], nrow(som.df), sum(s), min(nrow(som.df),100),
            as.integer(approx.ns[1]), as.integer(approx.ns[2])))
    }
    pops <- lapply(approx.ns, function(n) {
        #        nt <- pmax(n*(g/sum(g))*1*(s > 0), 0.1)
        nt <- pmax(n*(g/sum(g)), eps)
        # ensure na > 0, since FDR would be 0 for any alpha for na=0
        # XXX: the value 0.1 is totally arbitrary and might need to be
        # more carefully thought out.
        na <- pmax(s - nt, eps)
        cbind(nt=nt, na=na)
    })

    return(list(est.somatic.burden=approx.ns,
         binmids=as.numeric(names(g)),
         g=g, s=s, pops=pops))
}


#' FDR prior tables from candidate and germline VAFs
#'
#' Builds the tables of expected true mutations (`N_T`) and artifacts
#' (`N_A`) by VAF and depth that the FDR heuristic uses as priors. Used by
#' [compute_fdr_prior_data()]; the tables are then looked up for each site
#' by [estimate_fdr_priors()].
#'
#' Candidates and germline het SNPs are split by single cell depth: one
#' class per depth from 0 to the 80th percentile of germline depths
#' (`max.dp`), and one class for all higher depths. In each class,
#' [fcontrol()] bounds the number of true mutations and spreads them over
#' VAF bins; the maximum bound is used. `burden` sums the bounds over depth
#' classes: an estimate of the number of true mutations among the
#' candidates.
#'
#' The `ghet.loo` tables are for scoring germline het SNPs as if each were
#' a candidate (leave-one-out): they add 1 to every class's burden and
#' every candidate count, a shortcut that is right for any single site.
#'
#' The simulations are random; `random.seed` makes them reproducible. In
#' legacy mode the depth classes run one after another with the
#' Mersenne-Twister generator, as in the original SCAN2; otherwise they run
#' in parallel with [future.apply::future_lapply()].
#'
#' @param candidates,hsnps [data.table::data.table]s of somatic candidates
#'   and germline het SNPs with columns `af` and `dp`.
#' @param bins Number of VAF bins.
#' @param random.seed Random seed.
#' @param quiet If `FALSE`, report progress.
#' @param eps Minimum expected count (see [fcontrol()]).
#' @param legacy If `TRUE`, reproduce the original SCAN2's random numbers.
#' @return A list with `bins`, `max.dp`, `fcs` (the [fcontrol()] result of
#'   each depth class), `candidates.used`, `hsnps.used`, `burden` (integer
#'   minimum and maximum), `eps`, `b.vec` (maximum burden per class), `g.tab`
#'   and `s.tab` (germline and candidate counts, VAF bins by depth class),
#'   `nt.tab` and `na.tab` (see [make_nt_tab()]), `ghet.loo.nt.tab`,
#'   `ghet.loo.na.tab` and `mode` (`"legacy"` or `"new"`). Stops if there are
#'   candidates but no germline SNPs.
#' @family mutation models and fdr
#' @keywords internal
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' hsnps <- x@gatk[training.site == TRUE & muttype == "snv", .(af, dp)]
#' cands <- x@gatk[somatic.candidate == TRUE & muttype == "snv", .(af, dp)]
#' pd <- compute_fdr_prior_data_for_candidates(cands, hsnps, quiet=TRUE)
#' pd$burden
#' dim(pd$nt.tab)   # 20 VAF bins by depths 0 .. max.dp, and > max.dp
compute_fdr_prior_data_for_candidates <- function(candidates, hsnps, bins=20, random.seed=0, quiet=FALSE, eps=0.1, legacy=FALSE)
{
    if (nrow(hsnps) == 0 && nrow(candidates) > 0)
        stop(paste('0 hsnps provided but', nrow(candidates), 'candidate sites provided'))

    # fcontrol -> estimate_somatic_burden relies on simulations to
    # estimate the artifact:mutation ratio.
    if (!quiet) {
        cat(sprintf("estimating bounds on number of true mutations in candidate set (seed=%d)..\n",
            random.seed))
    }
    withr::local_seed(random.seed, .rng_kind='Mersenne-Twister')

    # split candidates by depth; collapse all depths beyond the 80th
    # percentile into one bin
    # if there are no hets, max.dp=0 will just generate some dummy tables.
    if (nrow(hsnps) > 0)
        max.dp <- as.integer(quantile(hsnps$dp, prob=0.8))
    else
        max.dp <- 0

    progressr::with_progress({
        if (!quiet) p <- progressr::progressor(along=0:(max.dp+1))

        # future_lapply makes it a little difficult to obtain legacy output because of
        # different handling of random seeds. it's probably possible to set future
        # parameters to use a single seed=0 MersenneTwister RNG, but i haven't 
        # explored that.
        if (legacy) {
            fcs <- lapply(c(0:max.dp), function(thisdp) {
                germ.df <- hsnps[dp == thisdp]
                som.df <- candidates[dp == thisdp]
                ret <- fcontrol(germ.df=germ.df, som.df=som.df, bins=bins, eps=eps, quiet=quiet)
                if (!quiet) p()
                ret
            })
            fc.max <- fcontrol(germ.df=hsnps[dp > max.dp],
                som.df=candidates[dp > max.dp],
                bins=bins, eps=eps, quiet=quiet)
            if (!quiet) p()
            fcs <- c(fcs, list(fc.max))
        } else {
            # non-legacy mode gives each depth its own random number stream.
            # use a special value of NA to signal the last depth bucket
            hsnps.by.depth <- lapply(c(0:max.dp,NA), function(thisdp) {
                if (is.na(thisdp)) {
                    # only the af and dp columns are used, don't copy the whole table
                    germ.df <- hsnps[dp > max.dp,.(af, dp)]
                    som.df <- candidates[dp > max.dp,.(af, dp)]
                } else {
                    germ.df <- hsnps[dp == thisdp,.(af, dp)]
                    som.df <- candidates[dp == thisdp,.(af, dp)]
                }
                list(germ.df=germ.df, som.df=som.df)
            })

            # Each depth's simulations use the random number stream that
            # future_lapply(future.seed=0) gave it when depths ran in future
            # workers (with_future_seed_streams()); they now run in turn.
            fcs <- with_future_seed_streams(length(hsnps.by.depth), seed=0, function(i) {
                thisdp <- hsnps.by.depth[[i]]
                ret <- fcontrol(germ.df=thisdp$germ.df, som.df=thisdp$som.df, bins=bins, eps=eps, quiet=quiet)
                if (!quiet) p()
                ret
            })
        }
    }, enable=TRUE)

    if (!quiet) {
        cat(sprintf("        profiled hSNP and candidate VAFs at depths %d .. %d\n",
            0, max.dp))
    }

    burden <- as.integer(
        c(sum(sapply(fcs, function(fc) fc$est.somatic.burden[1])),  # min est
          sum(sapply(fcs, function(fc) fc$est.somatic.burden[2])))  # max est
    )

    if (!quiet) {
        cat(sprintf("        estimated callable mutation burden range (%d, %d)\n",
            burden[1], burden[2]))
        cat("          -> using MAXIMUM burden\n")
        cat("        creating true (N_T) and artifact (N_A) count tables based on mutations expected to exist in candidate set..\n")
    }

    # all necessary data for making NT/NA tables
    b.vec <- sapply(fcs, function(fc) fc$est.somatic.burden[2])
    g.tab <- sapply(fcs, function(fc) fc$g)
    s.tab <- sapply(fcs, function(fc) fc$s)

    nt.tab <- make_nt_tab(list(bins=bins, eps=eps, b.vec=b.vec, g.tab=g.tab, s.tab=s.tab))
    na.tab <- make_na_tab(list(bins=bins, eps=eps, b.vec=b.vec, g.tab=g.tab, s.tab=s.tab))

    # these tables represent "partially adjusted" scores for leave-one-out (LOO)
    # calling of germline het SNPs or indels. the basic idea is to mimic a single
    # germline heterozygous SNP being left out of the germline set and added to
    # the somatic set. this should (a) increase the total estimated
    # somatic burden by 1 (i.e., b.vec+1) and (b) increase the somatic candidate
    # set by 1 as well (s.tab+1).
    #
    # (a) is the part that cannot be feasibly recalculated for every hSNP, since
    #     this is done by simulations
    # (b) may be slightly confusing because s.tab+1 means adding a new somatic
    #     site to every VAF bin at every depth. this would indeed be incorrect if
    #     taken as a whole, but in the case of any particular germline het
    #     site, only the (VAF, DP) cell in s.tab that matches the germline het
    #     is used. so adding 1 to the entire table is just a convenient shortcut.
    ghet.loo.nt.tab <- make_nt_tab(list(bins=bins, eps=eps, b.vec=b.vec+1, g.tab=g.tab, s.tab=s.tab+1))
    ghet.loo.na.tab <- make_na_tab(list(bins=bins, eps=eps, b.vec=b.vec+1, g.tab=g.tab, s.tab=s.tab+1))

    list(bins=bins, max.dp=max.dp, fcs=fcs, candidates.used=nrow(candidates),
        hsnps.used=nrow(hsnps), burden=burden,
        # eps, b.vec, g.tab and s.tab are sufficient to reproduce the final
        # N_T/N_A tabs nt.tab and na.tab. This can be useful for creating
        # partially adjusted N_T/N_A scores for hSNPs.
        eps=eps, b.vec=b.vec, g.tab=g.tab, s.tab=s.tab,
        nt.tab=nt.tab, na.tab=na.tab,
        ghet.loo.nt.tab=ghet.loo.nt.tab, ghet.loo.na.tab=ghet.loo.na.tab,
        mode=ifelse(legacy, 'legacy', 'new'))
}


# The future_lapply() version that compute_fdr_prior_data_for_candidates()
# replaces, kept for the tests that compare the two. It uses the R
# simulations (fcontrol_r(), estimate_somatic_burden_r()).
compute_fdr_prior_data_for_candidates_r <- function(candidates, hsnps, bins=20, random.seed=0, quiet=FALSE, eps=0.1, legacy=FALSE)
{
    if (nrow(hsnps) == 0 && nrow(candidates) > 0)
        stop(paste('0 hsnps provided but', nrow(candidates), 'candidate sites provided'))

    # fcontrol -> estimate_somatic_burden relies on simulations to
    # estimate the artifact:mutation ratio.
    if (!quiet) {
        cat(sprintf("estimating bounds on number of true mutations in candidate set (seed=%d)..\n",
            random.seed))
    }
    withr::local_seed(random.seed, .rng_kind='Mersenne-Twister')

    # split candidates by depth; collapse all depths beyond the 80th
    # percentile into one bin
    # if there are no hets, max.dp=0 will just generate some dummy tables.
    if (nrow(hsnps) > 0)
        max.dp <- as.integer(quantile(hsnps$dp, prob=0.8))
    else
        max.dp <- 0

    progressr::with_progress({
        if (!quiet) p <- progressr::progressor(along=0:(max.dp+1))

        # future_lapply makes it a little difficult to obtain legacy output because of
        # different handling of random seeds. it's probably possible to set future
        # parameters to use a single seed=0 MersenneTwister RNG, but i haven't 
        # explored that.
        if (legacy) {
            fcs <- lapply(c(0:max.dp), function(thisdp) {
                germ.df <- hsnps[dp == thisdp]
                som.df <- candidates[dp == thisdp]
                ret <- fcontrol(germ.df=germ.df, som.df=som.df, bins=bins, eps=eps, quiet=quiet)
                if (!quiet) p()
                ret
            })
            fc.max <- fcontrol(germ.df=hsnps[dp > max.dp],
                som.df=candidates[dp > max.dp],
                bins=bins, eps=eps, quiet=quiet)
            if (!quiet) p()
            fcs <- c(fcs, list(fc.max))
        } else {
            # non-legacy mode just parallelizes this step.  same strategy is used.
            # use a special value of NA to signal the last depth bucket
            hsnps.by.depth <- lapply(c(0:max.dp,NA), function(thisdp) {
                if (is.na(thisdp)) {
                    # only the af and dp columns are used, don't copy the whole table
                    germ.df <- hsnps[dp > max.dp,.(af, dp)]
                    som.df <- candidates[dp > max.dp,.(af, dp)]
                } else {
                    germ.df <- hsnps[dp == thisdp,.(af, dp)]
                    som.df <- candidates[dp == thisdp,.(af, dp)]
                }
                list(germ.df=germ.df, som.df=som.df)
            })

            fcs <- future.apply::future_lapply(hsnps.by.depth, function(thisdp) {
                single_thread_blas(quiet=TRUE)  # forked/multisession workers do not inherit the limit
                ret <- fcontrol_r(germ.df=thisdp$germ.df, som.df=thisdp$som.df, bins=bins, eps=eps, quiet=quiet)
                if (!quiet) p()
                ret
            },
            future.seed=0,
            future.globals=c('bins', 'eps', 'quiet'))
        }
    }, enable=TRUE)

    if (!quiet) {
        cat(sprintf("        profiled hSNP and candidate VAFs at depths %d .. %d\n",
            0, max.dp))
    }

    burden <- as.integer(
        c(sum(sapply(fcs, function(fc) fc$est.somatic.burden[1])),  # min est
          sum(sapply(fcs, function(fc) fc$est.somatic.burden[2])))  # max est
    )

    if (!quiet) {
        cat(sprintf("        estimated callable mutation burden range (%d, %d)\n",
            burden[1], burden[2]))
        cat("          -> using MAXIMUM burden\n")
        cat("        creating true (N_T) and artifact (N_A) count tables based on mutations expected to exist in candidate set..\n")
    }

    # all necessary data for making NT/NA tables
    b.vec <- sapply(fcs, function(fc) fc$est.somatic.burden[2])
    g.tab <- sapply(fcs, function(fc) fc$g)
    s.tab <- sapply(fcs, function(fc) fc$s)

    nt.tab <- make_nt_tab(list(bins=bins, eps=eps, b.vec=b.vec, g.tab=g.tab, s.tab=s.tab))
    na.tab <- make_na_tab(list(bins=bins, eps=eps, b.vec=b.vec, g.tab=g.tab, s.tab=s.tab))

    # these tables represent "partially adjusted" scores for leave-one-out (LOO)
    # calling of germline het SNPs or indels. the basic idea is to mimic a single
    # germline heterozygous SNP being left out of the germline set and added to
    # the somatic set. this should (a) increase the total estimated
    # somatic burden by 1 (i.e., b.vec+1) and (b) increase the somatic candidate
    # set by 1 as well (s.tab+1).
    #
    # (a) is the part that cannot be feasibly recalculated for every hSNP, since
    #     this is done by simulations
    # (b) may be slightly confusing because s.tab+1 means adding a new somatic
    #     site to every VAF bin at every depth. this would indeed be incorrect if
    #     taken as a whole, but in the case of any particular germline het
    #     site, only the (VAF, DP) cell in s.tab that matches the germline het
    #     is used. so adding 1 to the entire table is just a convenient shortcut.
    ghet.loo.nt.tab <- make_nt_tab(list(bins=bins, eps=eps, b.vec=b.vec+1, g.tab=g.tab, s.tab=s.tab+1))
    ghet.loo.na.tab <- make_na_tab(list(bins=bins, eps=eps, b.vec=b.vec+1, g.tab=g.tab, s.tab=s.tab+1))

    list(bins=bins, max.dp=max.dp, fcs=fcs, candidates.used=nrow(candidates),
        hsnps.used=nrow(hsnps), burden=burden,
        # eps, b.vec, g.tab and s.tab are sufficient to reproduce the final
        # N_T/N_A tabs nt.tab and na.tab. This can be useful for creating
        # partially adjusted N_T/N_A scores for hSNPs.
        eps=eps, b.vec=b.vec, g.tab=g.tab, s.tab=s.tab,
        nt.tab=nt.tab, na.tab=na.tab,
        ghet.loo.nt.tab=ghet.loo.nt.tab, ghet.loo.na.tab=ghet.loo.na.tab,
        mode=ifelse(legacy, 'legacy', 'new'))
}

#' Tables of expected true mutations and artifacts
#'
#' `make_nt_tab()` returns the expected number of true mutations (`N_T`) in
#' each VAF bin and depth class: the class's burden (`b.vec`) spread over
#' VAF bins in proportion to the germline het SNPs. `make_na_tab()` returns
#' the expected number of artifacts (`N_A`): the candidates in each bin
#' minus `N_T`. Used by [compute_fdr_prior_data_for_candidates()].
#'
#' All values are at least `eps`. A depth class with no candidates or no
#' germline SNPs gets `eps` in every bin.
#'
#' @param prior.data A list with `bins`, `eps`, `b.vec` (burden per depth
#'   class), `g.tab` and `s.tab` (germline and candidate counts, VAF bins by
#'   depth class), as returned by [compute_fdr_prior_data_for_candidates()].
#' @return A matrix with one row per VAF bin and one column per depth class.
#' @family mutation models and fdr
#' @keywords internal
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' pd <- x@fdr.prior.data$snv
#' nt <- make_nt_tab(pd)
#' na <- make_na_tab(pd)
#' nt[, 11:13]
#' na[, 11:13]
make_nt_tab <- function(prior.data) {
    sapply(seq_along(prior.data$b.vec), function(i) {
        S <- sum(prior.data$s.tab[,i])
        G <- sum(prior.data$g.tab[,i])
        if (S == 0 || G == 0)
            return(rep(prior.data$eps, prior.data$bins))
        # this has no effect other than avoiding NaN when no germline sites
        # are present. it causes the column in the table to be all 'eps' values.
        if (G == 0)
            G <- 1
        pmax(prior.data$b.vec[i] * (prior.data$g.tab[,i]/G), prior.data$eps)
    })
}

#' @rdname make_nt_tab
#' @export
make_na_tab <- function(prior.data) {
    nt.tab <- make_nt_tab(prior.data)
    sapply(seq_along(prior.data$b.vec), function(i) {
        S <- sum(prior.data$s.tab[,i])
        G <- sum(prior.data$g.tab[,i])
        if (S == 0 || G == 0)
            return(rep(prior.data$eps, prior.data$bins))
        pmax(prior.data$s.tab[,i] - nt.tab[,i], prior.data$eps)
    })
}


estimate_fdr_priors_old <- function(candidates, prior.data)
{
    fcs <- prior.data$fcs
    popbin <- ceiling(candidates$af * prior.data$bins)
    popbin[candidates$dp == 0 | popbin == 0] <- 1

    progressr::with_progress({
        dp <- candidates$dp
        p <- progressr::progressor(along=1:(length(dp)/100))
        nt.na <- future.apply::future_sapply(seq_along(dp), function(i) {
            single_thread_blas(quiet=TRUE)  # forked/multisession workers do not inherit the limit
            if (i %% 100 == 0) p()
            idx = min(dp[i], max.dp+1) + 1
            if (is.null(fcs[[idx]]$pops))
                c(0.1, 0.1)
            else
                fcs[[idx]]$pops$max[popbin[i],]
        })
    })

    list(nt=nt.na[1,], na=nt.na[2,])
}


#' Look up FDR priors for sites
#'
#' Returns the expected numbers of true mutations (`nt`) and artifacts
#' (`na`) for each site, from the tables made by
#' [compute_fdr_prior_data_for_candidates()], according to the site's VAF
#' bin and depth class. Used by [compute_fdr()].
#'
#' Sites with depth 0 or VAF 0 go in the first VAF bin, and depths above
#' `max.dp` in the last depth class.
#'
#' @param dp,af Depth and VAF of each site.
#' @param prior.data FDR prior data for one mutation type, as in
#'   `object@fdr.prior.data$snv`.
#' @param use.ghet.loo If `TRUE`, use the leave-one-out tables, for germline
#'   het SNPs scored as if they were candidates.
#' @return A list with numeric vectors `nt` and `na`, one value per site.
#' @family mutation models and fdr
#' @keywords internal
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' estimate_fdr_priors(dp=c(0, 10, 40), af=c(0, 0.2, 0.5),
#'     prior.data=x@fdr.prior.data$snv)
estimate_fdr_priors <- function(dp, af, prior.data, use.ghet.loo=FALSE)
{
    # New implementation of above using tables rather than loops
    # Update: try not to pass the whole @gatk table to avoid memory duplication
    # Assign each candidate mutation to a (VAF, DP) bin
    vafbin <- ceiling(af * prior.data$bins)
    vafbin[dp == 0 | vafbin == 0] <- 1
    dp.idx <- pmin(dp, prior.data$max.dp+1) + 1

    if (!use.ghet.loo) {
        nt.tab <- prior.data$nt.tab
        na.tab <- prior.data$na.tab
    } else {
        nt.tab <- prior.data$ghet.loo.nt.tab
        na.tab <- prior.data$ghet.loo.na.tab
    }
    list(nt=nt.tab[cbind(vafbin, dp.idx)], na=na.tab[cbind(vafbin, dp.idx)])
}



#' Lowest FDR at which a site would be called
#'
#' Given a site's p-value and the (alpha, beta) of a series of calling
#' thresholds, returns the lowest FDR, `alpha N_A / (alpha N_A + beta N_T)`,
#' among the thresholds at which the site would be called (alpha at least
#' the p-value). Used by [compute_fdr_legacy()].
#'
#' A threshold with alpha 1, beta 0 and FDR 1 is always included, so the
#' result is at most 1. A threshold with `alpha*na + beta*nt` of 0 has FDR
#' 0.
#'
#' @param pv The site's p-value.
#' @param alphas,betas Alpha and beta of each threshold.
#' @param nt,na Expected numbers of true mutations and artifacts (see
#'   [estimate_fdr_priors()]).
#' @return The minimum FDR, a single number.
#' @family mutation models and fdr
#' @keywords internal
#' @template ai-note
#' @export
#' @examples
#' min_fdr(pv=0.01, alphas=c(0.001, 0.01, 0.1), betas=c(0.2, 0.5, 0.9), nt=5, na=50)
min_fdr <- function(pv, alphas, betas, nt, na) {
    x <- data.frame(alpha=alphas, beta=betas, 
        fdr=ifelse(alphas*na + betas*nt > 0,
            alphas*na / (alphas*na + betas*nt), 0))
    x <- rbind(c(1, 0, 1), x)
    x <- x[pv <= x$alpha,] # passing values
    x <- x[x$fdr == min(x$fdr),,drop=FALSE]
    x$fdr[1]
}


#' FDR of each site, as in legacy SCAN2
#'
#' For each site, the lowest FDR at which it would be called under each
#' artifact model, as computed by the original SCAN2. Used by
#' [compute_fdr()] in legacy mode.
#'
#' For each site the model tables ([mut_model_tables()]) are computed and
#' the read counts are ordered from least to most probable under the
#' artifact model. Each cut-off along that order is a calling threshold,
#' with alpha the cumulative artifact probability and beta the cumulative
#' mutation probability; [min_fdr()] gives the lowest FDR among thresholds
#' that call the site. This needs the full tables, so it is slower than the
#' current method. Unlike the original code, the alpha and beta at the
#' minimum are not returned. Sites run in parallel with
#' [future.apply::future_mapply()].
#'
#' @inheritParams compute_pvs_and_betas
#' @param verbose If `TRUE`, show a progress bar.
#' @param nt,na Expected numbers of true mutations and artifacts at each
#'   site (see [estimate_fdr_priors()]).
#' @return A list with numeric vectors `lysis.fdr` and `mda.fdr`, one value
#'   per site (empty if there are no sites).
#' @family mutation models and fdr
#' @keywords internal
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' cand <- x@gatk[somatic.candidate == TRUE & muttype == "snv"][1:3]
#' # Match the sign of gp.mu to the VAF, as the pipeline does
#' gp.mu <- ifelse(cand$af < 0.5, -abs(cand$gp.mu), abs(cand$gp.mu))
#' compute_fdr_legacy(cand$scalt, cand$dp, gp.mu, cand$gp.sd, cand$nt, cand$na,
#'     verbose=FALSE)
#' cand[, .(lysis.fdr, mda.fdr)]
compute_fdr_legacy <- function(altreads, dp, gp.mu, gp.sd, nt, na, verbose=TRUE) {
    if (length(dp) == 0)
        return(list(lysis.fdr=numeric(0), mda.fdr=numeric(0)))

    progressr::with_progress({
        p <- progressr::progressor(along=1:max(1,length(dp)/100))
        fdrs <- future.apply::future_mapply(function(altreads, dp, gp.mu, gp.sd, nt, na, idx) {
            # Step1: compute dreads for all relevant models:
            # These dreads() calls are the most expensive part of genotyping
            tb <- mut_model_tables(dp, gp.mu, gp.sd)
    
            # compute BEFORE sorting, so that altreads+1 is the corret row
            lysis.pv <- sum(tb$pre[tb$pre <= tb$pre[altreads + 1]])
            mda.pv <- sum(tb$mda[tb$mda <= tb$mda[altreads + 1]])

            tb <- tb[order(tb$pre),]
            lysis.fdr <- min_fdr(pv=lysis.pv,
                alphas=cumsum(tb$pre), betas=cumsum(tb$mut), nt=nt, na=na)
        
            tb <- tb[order(tb$mda),]
            mda.fdr <- min_fdr(pv=mda.pv,
                alphas=cumsum(tb$mda), betas=cumsum(tb$mut), nt=nt, na=na)

            if (idx %% 100 == 1) p(amount=1)
            c(lysis.fdr=lysis.fdr, mda.fdr=mda.fdr)
        }, altreads, dp, gp.mu, gp.sd, nt, na, seq_along(dp))
    }, enable=verbose)

    list(lysis.fdr=fdrs[1,], mda.fdr=fdrs[2,])
}


#' Resample germline SNPs to match somatic candidates' spacing
#'
#' Chooses a subset of germline het SNPs whose distances to the nearest
#' other SNP are distributed like the distances from somatic candidates to
#' their nearest SNP. Sensitivity estimated on this subset is not inflated
#' by germline SNPs being closer to other SNPs (and so having better allele
#' balance estimates) than candidates. Used by
#' [gatk_resample_training_sites()].
#'
#' Distances are compared on a log10 scale with [get_distance_distn()]
#' (10 bp to 100 kb). Each SNP is kept with probability `ds / (M * dh)`
#' (rejection sampling), where `ds` and `dh` are the probabilities of its
#' distance bin among candidates and among SNPs. Larger `M` keeps fewer
#' SNPs; the result matches the candidates' distribution well only if
#' `ds / dh` is at most `M`. Somatic candidates are used rather than random
#' positions because they share the alignability of real sites.
#'
#' @param sites A data.frame of somatic candidates with columns `chr` and
#'   `pos`.
#' @param hsnps A data.frame of germline het SNPs with columns `chr` and
#'   `pos`, sorted by chromosome and position.
#' @param M Rejection sampling constant.
#' @param seed Random seed.
#' @return A list with `selection`, a data.frame with one row per SNP (in
#'   the order of `hsnps`) and columns `dist` (distance to the nearest SNP),
#'   `ds`, `dh`, `u` (the uniform random number) and `keep` (logical); and
#'   `dist.s` and `dist.h`, the two distance histograms. If either input has
#'   no rows, `selection` has no rows and the histograms are `NULL`.
#' @family allele balance model: estimates at candidate sites
#' @keywords internal
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' hsnps <- x@gatk[training.site == TRUE & muttype == "snv"]
#' cands <- x@gatk[somatic.candidate == TRUE & muttype == "snv"]
#' r <- resample_germline(cands, hsnps, M=20)
#' sum(r$selection$keep)
#' plot(r$dist.h$mids, r$dist.h$density, type="h", xlab="log10 distance",
#'     ylab="probability")
#' points(r$dist.s$mids, r$dist.s$density, col=2)
resample_germline <- function(sites, hsnps, M=50, seed=0) {
    # Short circuit here if 0 sites given. Try to replicate the data structure that
    # would be generated below to some extent.
    if (nrow(sites) == 0 || nrow(hsnps) == 0) {
        return(list(selection=data.frame(dist=integer(0), ds=NULL, dh=NULL, u=integer(0),
                keep=integer(0)),
            dist.s=NULL, dist.h=NULL)
        )
    }

    # XXX: Random position sampling: maybe add an option to use random
    # instead of somatic candidates?
    # Random positioning is not as realistic as all non-ref sites because
    # it doesn't account for alignability/mappability in the same way as
    # non-ref sites.
    #random.pos <- find_nearest_germline(som=data.frame(chr='X',
    #       pos=sort(as.integer(runif(n=1e5, min=min(spos$pos), max=max(spos$pos))))), 
    #   germ=data, chrs='X')
    #random.pos <- random.pos[abs(random.pos$pos-random.pos$nearest.het)>0,]

    # Distribution of candidates
    # Remember that the nearest hSNP must be on the same chromosome
    tmpsom <- find_nearest_germline(som=sites[order(sites$pos),],
        germ=hsnps,
        #chrs=unique(sites$chr))   # unique() might not preserve order
        chrs=sites$chr[!duplicated(sites$chr)])
    spos <- log10(abs(tmpsom$pos-tmpsom$nearest.het))

    # Distribution of hSNP distances
    # Since the training data are already sorted, diff() gives the distance
    # between this SNP and the next. Nearest SNP is the min of the distance
    # to the left and right.
    # Must split by chrom to prevent negative distance between the final
    # site on chr N and the first site on chr N+1
    hsnps$nearest.hsnp <- do.call(c, lapply(unique(hsnps$chr), function(chrom) {
        hsnps <- hsnps[hsnps$chr == chrom,]
        pmin(diff(c(0,hsnps$pos)), diff(c(hsnps$pos, max(hsnps$pos)+1)))
    }))
    hpos <- log10(hsnps$nearest.hsnp)

    # Approximate the distributions
    dist.s <- get_distance_distn(spos)
    dist.h <- get_distance_distn(hpos)
    ds <- dist.s$density[findInterval(hpos, dist.s$breaks, all.inside=TRUE)]
    dh <- dist.h$density[findInterval(hpos, dist.h$breaks, all.inside=TRUE)]
    
    withr::local_seed(seed)
    u <- runif(n=length(ds))
    list(selection=data.frame(dist=hsnps$nearest.hsnp, ds=ds, dh=dh, u=u, keep=u < ds / (M*dh)),
        dist.s=dist.s, dist.h=dist.h)
}
