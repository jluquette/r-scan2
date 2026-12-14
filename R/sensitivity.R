# Spatial sensitivity applies only to VAF-based calling! Not to mutation signature-based rescue!
# Use small tiles for parallelization (~1MB) because of basepair resolution.
DEPRECATED_compute_spatial_sensitivity_depth <- function(single.cell.id, bulk.id,
    static.filter.params, joint.dptab.path, genome.string, sens.tilewidth=1e3,
    grs.for.sens=genome_string_to_tiling(genome.string, tilewidth=sens.tilewidth, group='auto'),
    grs.for.parallelization=genome_string_to_tiling(genome.string, tilewidth=1e6, group='auto'),
    quiet=TRUE, report.mem=TRUE)
{
    warning("THIS METHOD IS DEPRECATED! IT IS ~10x SLOWER THAN AN EQUIVALENT METHOD USING bedtools map!")
    cat('Gathering read depth data for spatial somatic calling sensitivity using', length(grs.for.parallelization), 'chunks.\n')
    cat('Parallelizing with', future::nbrOfWorkers(), 'cores.\n')

    sfp <- static.filter.params

    progressr::with_progress({
        p <- progressr::progressor(along=seq_along(grs.for.parallelization))
        xs <- future.apply::future_lapply(seq_along(grs.for.parallelization), function(i) {
            single_thread_blas(quiet=TRUE)  # forked/multisession workers do not inherit the limit
            gr <- grs.for.parallelization[i,]

            # Only retain grs.for.sens windows that *start* in the
            # grs.for.parallelization window. This avoids assigning a grs.for.sens
            # window to 2 grs.for.parallelization windows if it spans the boundary.
            # There's probably a better way to do this.
            grs.for.sens2 <- GRanges(seqnames=seqnames(grs.for.sens),
                ranges=IRanges(start=start(grs.for.sens), width=1),
                seqinfo=seqinfo(grs.for.sens))
            gr2 <- grs.for.sens[IRanges::countOverlaps(grs.for.sens2, gr, minoverlap=1) > 0,]

            pc <- perfcheck(paste('read_depth_2sample', i),
                dp <- read_depth_2sample(path=joint.dptab.path, sc.sample=single.cell.id,
                    bulk.sample=bulk.id, keep.coords=TRUE,
                    # N.B. read_depth_2sample requires region to be a GRanges with only
                    # one range in it. Cases arise in regular use where excluding ranges
                    # from grs.for.sens that do not *start* in gr can lead to disjoint
                    # ranges. To be safe, read in depth info for the union of gr2 and gr
                    # (because gr2 can also extend outside of gr). This makes sure all
                    # possible depth data is available AND that only one contigous range
                    # is present in `region`.
                    region=reduce(c(gr, gr2)), quiet=quiet),
                report.mem=report.mem)
            p(class='sticky', pc, amount=0)

            # Set up several GRanges objects for the binnedAverage() method
            pc <- perfcheck(paste("compute.averages", i), {
                    dp.gr <- GRanges(seqnames=dp$chr, ranges=IRanges(dp$pos, width=1),
                        sc.dp=dp[[3]],
                        bulk.dp=dp[[4]],
                        # these are logical vectors: 1 if each single base is >=
                        # the filter cutoff. The binned average can then be multiplied by the width
                        # to recover number of bases.
                        base.gt.snv.sc.min.dp=dp[[3]] >= sfp$snv$min.sc.dp,
                        base.gt.snv.bulk.min.dp=dp[[4]] >= sfp$snv$min.bulk.dp,
                        base.gt.indel.sc.min.dp=dp[[3]] >= sfp$indel$min.sc.dp,
                        base.gt.indel.bulk.min.dp=dp[[4]] >= sfp$indel$min.bulk.dp,
                        seqinfo=seqinfo(gr2))
                    sc.dp <- mcolAsRleList(dp.gr, 'sc.dp')
                    bulk.dp <- mcolAsRleList(dp.gr, 'bulk.dp')
                    base.gt.snv.sc.min.dp <- mcolAsRleList(dp.gr, 'base.gt.snv.sc.min.dp')
                    base.gt.snv.bulk.min.dp <- mcolAsRleList(dp.gr, 'base.gt.snv.bulk.min.dp')
                    base.gt.indel.sc.min.dp <- mcolAsRleList(dp.gr, 'base.gt.indel.sc.min.dp')
                    base.gt.indel.bulk.min.dp <- mcolAsRleList(dp.gr, 'base.gt.indel.bulk.min.dp')
                    gr2 <- binnedAverage(gr2, sc.dp, 'mean.sc.dp')
                    gr2 <- binnedAverage(gr2, bulk.dp, 'mean.bulk.dp')
                    gr2 <- binnedAverage(gr2, base.gt.snv.sc.min.dp, 'mean.gt.snv.sc.min.dp')
                    gr2 <- binnedAverage(gr2, base.gt.snv.bulk.min.dp, 'mean.gt.snv.bulk.min.dp')
                    gr2 <- binnedAverage(gr2, base.gt.indel.sc.min.dp, 'mean.gt.indel.sc.min.dp')
                    gr2 <- binnedAverage(gr2, base.gt.indel.bulk.min.dp, 'mean.gt.indel.bulk.min.dp')
                }, report.mem=report.mem)
            p(class='sticky', pc, amount=1)

            data.table(chr=as.character(seqnames(gr2)), start=start(gr2), end=end(gr2),
                mean.sc.dp=gr2$mean.sc.dp, mean.bulk.dp=gr2$mean.bulk.dp,
                bases.gt.snv.sc.min.dp=width(gr2) * gr2$mean.gt.snv.sc.min.dp,
                bases.gt.snv.bulk.min.dp=width(gr2) * gr2$mean.gt.snv.bulk.min.dp,
                bases.gt.indel.sc.min.dp=width(gr2) * gr2$mean.gt.indel.sc.min.dp,
                bases.gt.indel.bulk.min.dp=width(gr2) * gr2$mean.gt.indel.bulk.min.dp
            )
        })
    }, enable=TRUE)

    return(rbindlist(xs))  # decide if we want to keep this as a GRanges object or not
}



# Spatial sensitivity applies only to VAF-based calling! Not to mutation signature-based rescue!
# IMPORTANT: grs.for.sens must match the GRanges used for compute.spatial.sensitivity.depth().
# N.B. do NOT try to rewrite this function to use a SCAN2 object as argument. future()'s multi-
# core implementation copies the entire parent memory space to each child thread no matter how I
# try to prevent it. For human genomes, this means a waste of ~2-2.5G of RAM per thread.

#' Allele balance at the midpoint of every sensitivity window
#'
#' Estimates the allele balance (AB) Gaussian process at the midpoint of
#' each window of `grs.for.sens`, in parallel. The result is the AB part of
#' the covariates used to model spatial somatic sensitivity. Used by the
#' SCAN2 pipeline's AB model covariate step (`abmodel_covariates.R`).
#'
#' Windows are processed in chunks of `grs.for.parallelization` with
#' [future.apply::future_lapply()]; each window is assigned to the chunk
#' its start falls in. For each chunk, the germline training sites of the
#' single cell are read from the integrated table and the AB model is
#' evaluated at the window midpoints. Chunks without training sites are
#' skipped. The function takes plain arguments rather than a
#' [SCAN2][SCAN2-class] object because forked workers would otherwise copy
#' the whole object (2-2.5 GB for a human genome) into each worker.
#'
#' Spatial sensitivity applies only to VAF-based calls, not to signature
#' rescue.
#'
#' @param single.cell.id Name of the single cell, as in the integrated table.
#' @param ab.fits AB model parameter fits for the cell (as read by
#'   [add_ab_fits()]).
#' @param integrated.table.path Path to the tabix-indexed integrated table.
#' @param genome.string Genome string. Not used.
#' @param sens.tilewidth Window width. Not used; the windows come from
#'   `grs.for.sens`.
#' @param grs.for.sens [GenomicRanges::GRanges] of windows at which to
#'   estimate AB, generated outside this function. Must match the windows of
#'   the depth covariates.
#' @param grs.for.parallelization [GenomicRanges::GRanges] of chunks for
#'   parallel processing; by default about 10 chunks covering `grs.for.sens`.
#' @param quiet If `FALSE`, print progress of training site reading.
#' @param report.mem Passed to [perfcheck()].
#' @return A [data.table::data.table] with `chr`, `start` and `end` of each
#'   window followed by the AB model estimates at its midpoint (`gp.mu`,
#'   `gp.sd`).
#' @family sensitivity and mutation burden
#' @template ai-note
#' @keywords internal
#' @export
#' @examples
#' \dontrun{
#' # Needs an integrated table, AB fits and pipeline-generated windows
#' load("fits.rda")   # loads `fits`
#' windows <- genome_string_to_tiling("hs37d5", tilewidth=1000)
#' ab <- compute_spatial_sensitivity_abmodel(single.cell.id="h25", ab.fits=fits,
#'     integrated.table.path="integrated_table.tab.gz", genome.string="hs37d5",
#'     grs.for.sens=windows)
#' }
compute_spatial_sensitivity_abmodel <- function(
    single.cell.id, ab.fits, integrated.table.path, genome.string, sens.tilewidth=1e3,
    grs.for.sens,  # no longer suggest a default. these bins are externally generated
    #grs.for.sens=genome_string_to_tiling(genome.string, tilewidth=sens.tilewidth, group='auto'),
    grs.for.parallelization=analysis_set_tiling_for_parallelization_helper(regions=GenomicRanges::reduce(grs.for.sens), total.tiles=10),
    quiet=TRUE, report.mem=TRUE)
{
    cat('Estimating genome-wide AB for spatial somatic calling sensitivity using', length(grs.for.parallelization), 'chunks.\n')
    cat('Parallelizing with', future::nbrOfWorkers(), 'cores.\n')
    # Necessary for AB estimation (infer_gp uses matrix multiplication)
    single_thread_blas()

    cat('Estimating AB at window mid-points..\n')
    progressr::with_progress({
        p <- progressr::progressor(along=seq_along(grs.for.parallelization))
        p(amount=0, class='sticky', perfcheck(print.header=TRUE))
        xs <- future.apply::future_lapply(seq_along(grs.for.parallelization), function(i) {
            single_thread_blas(quiet=TRUE)  # forked/multisession workers do not inherit the limit
            gr <- grs.for.parallelization[i,]

            # Only retain grs.for.sens windows that *start* in the
            # grs.for.parallelization window. This avoids assigning a grs.for.sens
            # window to 2 grs.for.parallelization windows if it spans the boundary.
            # There's probably a better way to do this.
            grs.for.sens2 <- GRanges(seqnames=seqnames(grs.for.sens),
                ranges=IRanges(start=start(grs.for.sens), width=1),
                seqinfo=seqinfo(grs.for.sens))
            gr2 <- grs.for.sens[IRanges::countOverlaps(grs.for.sens2, gr, minoverlap=1) > 0,]

            pc <- perfcheck(paste('get.training.sites',i),
                    training.sites <- get_training_sites_for_abmodel_by_range(
                        # N.B. get.training.sites.for.abmodel.by.rnage requires `region` to be
                        # a GRanges with only
                        # one range in it. Cases arise in regular use where excluding ranges
                        # from grs.for.sens that do not *start* in gr can lead to disjoint
                        # ranges. To be safe, read in training sites covering the union of gr2
                        # and gr (because gr2 can also extend outside of gr). This makes sure all
                        # possible training sites are available AND that only one contigous range
                        # is present in `region`.
                        region=reduce(c(gr, gr2)),
                        integrated.table.path=integrated.table.path,
                        single.cell.id=single.cell.id, quiet=quiet),
                report.mem=report.mem)
            p(class='sticky', amount=0, pc)

            if (nrow(training.sites) == 0) {
                pc <- paste('skipping compute.ab', i, '(empty)')
                ret <- NULL
            } else {
                pc <- perfcheck(paste('compute.ab',i),
                        ab <- compute_ab_given_sites_and_training_data(
                            sites=data.table(chr=as.character(seqnames(gr2)), pos=(end(gr2)+start(gr2)) / 2),
                            training.hsnps=training.sites,
                            ab.fits=ab.fits, quiet=TRUE),  # have to set quiet=TRUE or progress bar will get overridden
                    report.mem=report.mem)
                ret <- cbind(data.table(chr=as.character(seqnames(gr2)), start=start(gr2), end=end(gr2)), ab)
            }
            p(class='sticky', amount=1, pc)

            ret
        })
    }, enable=TRUE)

    return(rbindlist(xs))
}


#' Model somatic sensitivity across the genome
#'
#' Fits a logistic regression that predicts, for each genomic window, the
#' fraction of germline heterozygous training sites that SCAN2 would call.
#' Since germline sites are called with the same model as somatic mutations,
#' this predicts somatic calling sensitivity in every window, including
#' windows with few or no germline sites. Used by
#' [compute_sensitivity_models()].
#'
#' The response is the number of training sites that pass versus fail in
#' each window, for one mutation type and one allele (major or minor). The
#' covariates are `abs(gp.mu)` and `gp.sd` (the AB model's mean and
#' uncertainty), the number of bases meeting the single cell and bulk depth
#' cutoffs, the number of training sites in neighboring windows,
#' `mean.sc.dp` and its standardized log `norm.mean.sc.dp`, and an
#' indicator for each sex chromosome in `sex.chroms`. The model is fit on
#' windows with `hold.out == FALSE`; predictions are made for all windows,
#' so assess the model on the held-out windows only (see
#' [assess_predicted_somatic_sensitivity()]).
#'
#' "Major" and "minor" alleles are the more and less amplified alleles at a
#' site, judged from the training site's VAF (at least or below 0.5).
#'
#' @param tiles A [data.table::data.table] of sensitivity windows, like
#'   `object@spatial.sensitivity$data` (see [add_sensitivity_covariates()]
#'   and [compute_sensitivity_models()]), including `hold.out` and
#'   `norm.mean.sc.dp`. A prediction column is added to it by reference.
#' @param muttype `"snv"` or `"indel"`.
#' @param alleletype `"maj"` (major allele) or `"min"` (minor allele).
#' @param sex.chroms Names of sex chromosomes for which an indicator column
#'   `is.<chrom>` exists in `tiles`; each becomes a covariate.
#' @param random.seed Random seed set while fitting, in case [stats::glm()]
#'   is not deterministic.
#' @return The fitted [stats::glm()] model. As a side effect, the column
#'   `pred.<muttype>.<alleletype>`, the predicted sensitivity (between 0 and
#'   1, `NA` where the covariates are missing), is added to `tiles` by
#'   reference.
#' @family sensitivity and mutation burden
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' tiles <- data.table::copy(x@spatial.sensitivity$data)
#' m <- model_somatic_sensitivity(tiles, muttype="snv", alleletype="maj")
#' coef(m)
#' summary(tiles$pred.snv.maj)
model_somatic_sensitivity <- function(tiles, muttype=c('snv', 'indel'), alleletype=c('maj', 'min'), sex.chroms=c(), random.seed=0) {
    muttype <- match.arg(muttype)
    alleletype <- match.arg(alleletype)

    # only use the columns corresponding to this muttype/alleletype
    tstr <- paste0(muttype, '.n.training.', alleletype)
    pstr <- paste0(muttype, '.n.training.passed.', alleletype)
    bsc <- paste0('bases.gt.', muttype, '.sc.min.dp')
    bblk <- paste0('bases.gt.', muttype, '.bulk.min.dp')
    nbr <- paste0(muttype, '.n.training.neighborhood')

    model.lhs <- paste0('cbind(', pstr, ', ', tstr, ' - ', pstr, ')')

    # experimental: add log10(depth) to model the negative effect of extreme depth.
    # reasonable depth values is positively related with sensitivity.  now seems to be better
    model.rhs <- paste(
        c('abs(gp.mu)', bsc, bblk, nbr, 'gp.sd', 'mean.sc.dp', 
          # 'I(log10(1+mean.sc.dp))',
          'norm.mean.sc.dp',
          # recycle0 - if length(sex.chroms)=0, then paste(.) returns a 0-length result
          paste0('is.', sex.chroms, recycle0=TRUE)),
        collapse=" + ")

    # Build model
    withr::local_seed(random.seed)  # glm may not be deterministic. Just be safe.
    model <- glm(paste(model.lhs, '~', model.rhs), family=binomial, data=tiles[hold.out == FALSE])

    # Predict on the entire data table (INCLUDING training data) and save predictions
    # to caller's table by reference.
    # To ASSESS the model, only consider the predictions on the hold.out==TRUE set.
    predname <- paste0('pred.', muttype, '.', alleletype)
    # 1/(1+exp(-x)) is inverse logit to transform -inf..+inf values to probabilities in [0,1]
    # rankdeficient: important for memory usage. predict() often fails on, e.g., 0-copy
    #       sex chromosomes. when it fails, the default behavior is to attach an attr()
    #       with a named vector of all sites that fail.  for just chrY, this vector is
    #       ~10 Mb in size.  this large attribute is copied to any table that uses the
    #       predname column, so the several copies of the table produced for alleletype=maj,
    #       min and both all receive a copy.  Those copies are further propagated through
    #       glm() calls (which save a copy their input in the model object).
    tiles[, (predname) := 1/(1+exp(-predict(object=model, newdata=.SD, rankdeficient='NA')))]

    model
}


# convenience function to pare down @spatial.sensitivity to columns relevant
# only to a specific (muttype, alleletype) combo. the returned data.table will
# have columns named "pred", "npass", "ntotal" regardless of which (muttype,
# alleletype) pair was passed.
#
# alleletype='both' takes the average predicted sensitivity of major and minor
#   alleles, representing the assumption that somatic mutations are equally
#   likely to occur on either allele. this assumption is not always a good one:
#   e.g., balancer chromosomes, perhaps Barr bodies, etc.

#' Spatial sensitivity by predicted sensitivity stratum
#'
#' Groups the genome's sensitivity windows by their predicted somatic
#' sensitivity and, in each group, measures the actual sensitivity on
#' germline training sites and counts somatic calls. Use it to check the
#' sensitivity model, and as the input of the experimental burden
#' estimators.
#'
#' `select_muttype_and_alleletype()` extracts, for one mutation type and
#' allele type, the columns `hold.out`, `pred` (predicted sensitivity),
#' `npass` and `ntotal` (training sites called and total) and `ncalls`
#' (somatic calls). For `alleletype="both"`, `pred` is the mean of the major
#' and minor allele predictions, which assumes that mutations are equally
#' likely on either allele; this is not always true (e.g. balancer
#' chromosomes, perhaps Barr bodies).
#'
#' `stratify_tiles_by_somatic_sensitivity()` rounds `pred` to
#' `stratify.sensitivity.digits` decimals and sums over windows with the
#' same value. More digits follow the model more closely but split the
#' genome into smaller strata with fewer sites each, which makes the
#' measured sensitivity noisier; 2 works well in practice.
#'
#' `assess_predicted_somatic_sensitivity()` stratifies only the held-out
#' windows, which were not used to fit the model, so that predicted and
#' measured sensitivity can be compared fairly.
#'
#' @param object A [SCAN2][SCAN2-class] object on which
#'   [compute_sensitivity_models()] has been run.
#' @param data The sensitivity window table; by default
#'   `object@spatial.sensitivity$data`. Give `data` instead of `object` to
#'   use another table.
#' @param muttype `"snv"` or `"indel"`.
#' @param alleletype `"both"`, `"maj"` (major allele) or `"min"` (minor
#'   allele).
#' @param stratify.sensitivity.digits Number of decimals to which predicted
#'   sensitivity is rounded to form strata.
#' @return A [data.table::data.table].
#'   `select_muttype_and_alleletype()`: one row per window with columns
#'   `hold.out`, `pred`, `npass`, `ntotal` and `ncalls`. The other two: one
#'   row per stratum, ordered by `pred`, with columns `pred`, `npass`,
#'   `ntotal`, `sens` (`npass/ntotal`, `NaN` when a stratum has no training
#'   sites), `ncalls` and `n` (number of windows). Windows with no
#'   prediction form a stratum with `pred = NA`.
#' @family sensitivity and mutation burden
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' head(select_muttype_and_alleletype(x, muttype="snv", alleletype="maj"))
#' head(stratify_tiles_by_somatic_sensitivity(x, muttype="snv", alleletype="maj"))
#' head(assess_predicted_somatic_sensitivity(x, muttype="snv", alleletype="maj"))
select_muttype_and_alleletype <- function(object, data=object@spatial.sensitivity$data, muttype=c('snv', 'indel'), alleletype=c('both', 'maj', 'min')) {
    muttype <- match.arg(muttype)
    alleletype <- match.arg(alleletype)
    
    if (alleletype == 'both') {
        pred.maj <- paste0('pred.', muttype, '.maj')
        pred.min <- paste0('pred.', muttype, '.min')
        ret <- data[, .(hold.out,
            pred=(get(pred.maj) + get(pred.min)) / 2,
            npass=get(paste0(muttype, '.n.training.passed')),
            ntotal=get(paste0(muttype, '.n.training')),
            ncalls=get(paste0(muttype, '.n.calls')))]
    } else {
        ret <- data[, .(hold.out,
            pred=get(paste0('pred.', muttype, '.', alleletype)),
            npass=get(paste0(muttype, '.n.training.passed.', alleletype)),
            ntotal=get(paste0(muttype, '.n.training.', alleletype)),
            ncalls=get(paste0(muttype, '.n.calls.', alleletype)))]
    }
    ret
}


#' @rdname select_muttype_and_alleletype
#' @export
assess_predicted_somatic_sensitivity <- function(object, muttype=c('snv', 'indel'), alleletype=c('both', 'maj', 'min'))
{
    # For assessing the model, need to use only the held-out tiles that were not
    # used for training.
    # ntotal > 0 makes the comparison similar to genome-wide mean germline sens.
    stratify_tiles_by_somatic_sensitivity(
        data=object@spatial.sensitivity$data[hold.out == TRUE],
        muttype=muttype, alleletype=alleletype)
}


# Return a table for the named covariate with:
#   - binned covariate value
#   - sensitivity for all combinations of:
#       * muttype=snv, indel 
#       * allele=maj, min
#       * sensitivity=measured (at hSNPs), predicted (by model)
#   - number of tiles in genome with this binned cov value

#' Measured and predicted sensitivity by covariate value
#'
#' Bins the sensitivity windows by the value of one covariate of the
#' sensitivity model and, for each bin, reports the sensitivity measured on
#' germline training sites and the mean predicted sensitivity, for SNVs and
#' indels on the major and minor alleles. Use it to see how one covariate
#' relates to sensitivity and how well the model follows it.
#'
#' Covariates are binned as follows: `"abs(gp.mu)"` and `"gp.sd"`, absolute
#' value rounded to `cov.bin.digits`; `"mean.sc.dp"`, rounded to an
#' integer; `"norm.mean.sc.dp"`, rounded to `cov.bin.digits`;
#' `"I(log10(1 + mean.sc.dp))"`, that transform of `mean.sc.dp` rounded to
#' `cov.bin.digits`; a sex chromosome indicator such as `"is.XTRUE"` (the
#' name of the model coefficient), `TRUE` or `FALSE`. Any other name must be
#' a column of the window table and is used as is. Windows with no bulk
#' depth (essentially unassembled regions) are excluded.
#'
#' @param object A [SCAN2][SCAN2-class] object on which
#'   [compute_sensitivity_models()] has been run.
#' @param cov Covariate name, as it appears among the model coefficients,
#'   e.g. `"abs(gp.mu)"`, `"gp.sd"` or `"mean.sc.dp"`.
#' @param cov.bin.digits Number of decimals for binning continuous
#'   covariates.
#' @return A [data.table::data.table] with one row per covariate bin,
#'   ordered by `cov`, with columns `cov` (bin value), `cov.name`,
#'   measured sensitivities `snv.sens.maj`, `snv.sens.min`,
#'   `indel.sens.maj`, `indel.sens.min` (`NaN` for bins with no training
#'   sites), predicted sensitivities `pred.snv.sens.maj` etc., and
#'   `n.tiles`.
#' @family sensitivity and mutation burden
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' head(assess_covariate(x, "gp.sd"))
assess_covariate <- function(object, cov, cov.bin.digits=2) {
    xform <- identity
    cov.name <- cov
    if (cov == 'abs(gp.mu)' || cov == 'gp.sd') {
        # abs(gp.mu) must be mapped to gp.mu because the column in the table is named gp.mu
        # the "abs(gp.mu)" name is kept as the name of the covariate (in cov.name) because
        # that's the coef name in the model.
        if (cov == 'abs(gp.mu)')
            cov <- 'gp.mu'

        # abs() does nothing for gp.sd, which is >0. Just want round(2)
        xform <- function(x) round(abs(x),cov.bin.digits)
    } else if (cov == 'mean.sc.dp') {
        xform <- function(x) round(x,0)   # integerize, but nearest
    } else if (cov == 'norm.mean.sc.dp') {
        xform <- function(x) round(x, cov.bin.digits)
    } else if (cov == 'I(log10(1 + mean.sc.dp))') {
        cov <- 'mean.sc.dp'
        xform <- function(x) round(log10(1+x), cov.bin.digits)
    # E.g., when "X" is the name of chromosome X, the model will have a covariate
    # named is.XTRUE.  Code here avoids assuming the name of the sex chromosomes.
    } else if (substr(cov, 1, 3) == 'is.' && substr(cov, nchar(cov)-3, nchar(cov)) == 'TRUE') {
        cov <- 'chr'
        xform <- function(x) x == sub('^is.', '', sub('TRUE$', '', cov.name))
    }

    # is.na(mean.bulk.dp) is essentially an alias for tiles in unassembled genome
    # regions. there are ~71 tiles containing hSNPs with is.na(mean.bulk.dp) vs.
    # 195,046 tiles with no hSNPs in the neighborhood of +/- 10kb.
    object@spatial.sensitivity$data[!is.na(mean.bulk.dp),
        .(cov.name=..cov.name,
          snv.sens.maj=sum(snv.n.training.passed.maj, na.rm=TRUE) / sum(snv.n.training.maj, na.rm=TRUE),
          snv.sens.min=sum(snv.n.training.passed.min, na.rm=TRUE) / sum(snv.n.training.min, na.rm=TRUE),
          pred.snv.sens.maj=mean(pred.snv.maj, na.rm=TRUE),
          pred.snv.sens.min=mean(pred.snv.min, na.rm=TRUE),
          indel.sens.maj=sum(indel.n.training.passed.maj, na.rm=TRUE) / sum(indel.n.training.maj, na.rm=TRUE),
          indel.sens.min=sum(indel.n.training.passed.min, na.rm=TRUE) / sum(indel.n.training.min, na.rm=TRUE),
          pred.indel.sens.maj=mean(pred.indel.maj, na.rm=TRUE),
          pred.indel.sens.min=mean(pred.indel.min, na.rm=TRUE),
          n.tiles=nrow(.SD)),
        by=.(cov=xform(get(cov)))][order(cov)]
}


# predicted sensitivity is rounded to `stratify.sensitivity.digits` decimals. 2 is
# good in practice. increasing the digits will use a closer approximation of the
# model's sensitivity, which could increase accuracy in some cases. however, more
# digits will also divide the genome into more, finer regions, thereby decreasing
# the number of somatic calls and germline sites in each region. this reduction in
# sites increases noise in sensitivity estimates, which may outweigh the increase
# in accuracy gained by using more digits from the predicted sensitivity.
#' @rdname select_muttype_and_alleletype
#' @export
stratify_tiles_by_somatic_sensitivity <- function(object, data=object@spatial.sensitivity$data,
    muttype=c('snv', 'indel'), alleletype=c('both', 'maj', 'min'), stratify.sensitivity.digits=2)
{
    ret <- select_muttype_and_alleletype(data=data, muttype=muttype, alleletype=alleletype)

    ret[, .(npass=sum(npass), ntotal=sum(ntotal),
            sens=sum(npass)/sum(ntotal),
            ncalls=sum(ncalls),
            n=nrow(.SD)), by=.(pred=round(pred, stratify.sensitivity.digits))][order(pred)]
}


# as above, when comparing spatial and germline L-O-O estimates of sensitivity,
# windows with 0 germline sites must be excluded. However, do not need to
# consider hold.out vs. training.
# keep.germline.zeros=TRUE may provide a better genome-wide extrapolation of
# sensitivity because germline L-O-O estimates cannot, by definition, provide
# information about regions of the genome where no germline variants are
# present.

#' Genome-wide somatic sensitivity summary
#'
#' Summarizes, for each mutation type and allele type, the sensitivity
#' measured on germline training sites and the distribution of predicted
#' somatic sensitivity over the genome's windows. [compute_sensitivity_models()]
#' stores this in `object@spatial.sensitivity$somatic.sensitivity`.
#'
#' Windows without a prediction are excluded. Unless `keep.germline.zeros`
#' is `TRUE`, windows without germline training sites are excluded too, which
#' makes the predicted values comparable to the germline measurement (which
#' cannot cover such windows). Keeping them may give a better genome-wide
#' extrapolation, since germline sites cannot inform regions without them.
#'
#' @inheritParams select_muttype_and_alleletype
#' @param muttype One or more of `"snv"` and `"indel"`.
#' @param alleletype One or more of `"both"`, `"maj"` and `"min"`.
#' @param keep.germline.zeros If `TRUE`, include windows with no germline
#'   training sites.
#' @return A named list with one element per `muttype`: a matrix with one
#'   column per `alleletype` and rows `germline.training` (fraction of
#'   training sites called), `predicted.somatic.mean`,
#'   `predicted.somatic.stdev`, `predicted.somatic.q25` and
#'   `predicted.somatic.q75`. An error if both `object` and `data` are given.
#' @family sensitivity and mutation burden
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' somatic_sensitivity(x)
#' somatic_sensitivity(data=x@spatial.sensitivity$data, muttype="snv", alleletype="maj")
somatic_sensitivity <- function(object, data=object@spatial.sensitivity$data,
    muttype=c('snv', 'indel'), alleletype=c('both', 'maj', 'min'), keep.germline.zeros=FALSE)
{
    if (!missing(object) && !missing(data))
        stop('exactly one of `object` or `data` may be specified')

    muttype <- match.arg(muttype, several.ok=TRUE)
    alleletype <- match.arg(alleletype, several.ok=TRUE)

    setNames(lapply(muttype, function(mt) {
        ret <- do.call(cbind, lapply(alleletype, function(at) {
            this.ret <- select_muttype_and_alleletype(data=data, muttype=mt, alleletype=at)
            unlist(this.ret[!is.na(pred) & (keep.germline.zeros | ntotal > 0),
                .(germline.training=sum(npass)/sum(ntotal),
                  predicted.somatic.mean=mean(pred, na.rm=TRUE),
                  predicted.somatic.stdev=sd(pred, na.rm=TRUE),
                  predicted.somatic.q25=quantile(pred, prob=0.25, na.rm=TRUE),
                  predicted.somatic.q75=quantile(pred, prob=0.75, na.rm=TRUE))
            ])
        }))
        colnames(ret) <- alleletype
        ret
    }), muttype)
}


# *********** EXPERIMENTAL TOTAL MUTATION BURDEN ESTIMATORS ************
# Use an EQUAL-BURDEN ASSUMPTION across major and minor alleles to estimate
# total somatic burden. That is, assume that the same number of mutations
# occur on the major allele (VAF >= 50%) as the minor allele. This assumption
# is helpful because sensitivity on the minor allele is much lower than the
# major allele and leads to noisier estimates. The allele that is major or
# minor changes with genome location; it does not refer to either the maternal
# or paternal allele (in humans).
#
# MAJOR RESERVATIONS: in low mutation burden settings, the regression on
# sensitivity for the negative binomial and poisson models below can fail
# if the few calls happen to land in low sensitivity bins.  Further,
# sensitivity should not have an exponential relationship with the call
# rate as the count models both imply; it should have a simple linear
# relationship.  As such, model (4) might be the best estimate by directly
# estimating the mean mutation rate per tile, assuming all tiles have the
# same mutation rate (which is not true). The main drawback of the mean
# estimator is that it is often skewed by calls in low sensitivity
# bins (which could be false positive calls or poorly predicted sens.) and/or
# small bins.  The other methods include the bin size in the probablistic
# model, which mitigates the extra noise of small bins to some degree.
#
# Finally, even though we try to ensure a model fit succeeds, there remain
# corner cases where one of these models will fail to fit for numerical
# reasons. This is handled by tryCatch() and, when failure occurs, the
# model will be NULL.
#
# 4 methods are used to produce a total burden estimate (i.e., corrected for
# somatic mutation detection sensitivity) by first stratifying the genome into
# (non-contiguous) bins with similar somatic sensitivity ("similar" is controlled
# by stratify.sensitivity.digits). 
#
# In order of worst to best, the methods are:
#   1. Negative binomial simulation. In each bin i, simulate the number of false
#      negative mutations via
#         N_i = # of somatic mutation calls in bin i
#         X_i ~ NegBin(size=N_i, prob=sensitivity_i).
#      The total number of mutations per bin is then X_i + N_i and summing over i
#      gives the total number of mutations in the genome.  This method suffers
#      from the fact that NegBin is not applicable to N_i=0 or sensitivity_i=0,
#      so many bins must be assigned X_i=0.

#' Experimental mutation burden estimators from sensitivity strata
#'
#' Four experimental ways to estimate the total number of somatic
#' mutations, correcting for detection sensitivity, from a table of
#' sensitivity strata. They are applied by
#' [estimate_burden_by_spatial_sensitivity()]; SCAN2's reported burden comes
#' from [compute_mutburden()] instead.
#'
#' The genome is first split into (non-contiguous) strata of similar
#' predicted sensitivity (see [stratify_tiles_by_somatic_sensitivity()]).
#' Only strata with measured sensitivity above 0 and at least one germline
#' site are used to fit; the extrapolation is to all windows, at 100%
#' sensitivity. In order from worst to best, according to the author:
#'
#' 1. `sim_negbin_estimator()`: in each stratum with `ncalls > 0`, simulate
#'    the missed mutations as `NegBin(size=ncalls, prob=sens)` and add the
#'    calls; sum over strata. Strata with no calls contribute 0, since the
#'    negative binomial needs `size > 0`.
#' 2. `poisson_estimator()`: Poisson regression of `ncalls` on `sens` with
#'    offset `log(n)`, i.e. the mutation rate per window as a function of
#'    sensitivity; predicts the count for all windows at `sens = 1`. Assumes
#'    that sensitivity is independent of any spatial bias in where
#'    mutations occur.
#' 3. `negbin_estimator()`: the same with a negative binomial regression
#'    ([MASS::glm.nb()]), which adds overdispersion.
#' 4. `mean_estimator()`: the mean over strata of `ncalls / sens / n`, the
#'    sensitivity-corrected rate per window, times the number of windows.
#'    Strata with no or zero prediction are excluded.
#'
#' Caveats: with few calls, the regressions can fail if the calls fall in
#' low-sensitivity strata, and both count models imply an exponential
#' relationship between sensitivity and call rate when it should be linear.
#' The mean estimator assumes every window has the same rate and is skewed
#' by calls in low-sensitivity or small strata. A regression that fails to
#' fit gives a `NULL` model.
#'
#' @param strat.tab A sensitivity strata table from
#'   [stratify_tiles_by_somatic_sensitivity()], with columns `pred`, `sens`,
#'   `ntotal`, `ncalls` and `n`.
#' @param n.sims Number of simulations.
#' @return A list with element `burden`, the estimated number of mutations
#'   in the stratified windows, plus:
#'
#'   * `sim_negbin_estimator()`: `n.sims`, `mean`, `median`, `ci95` and
#'     `ci.99` (quantiles) and `sims`, the simulated totals.
#'   * `poisson_estimator()`, `negbin_estimator()`: `model`, the fitted
#'     model or `NULL`.
#'   * `mean_estimator()`: `rate.per.tile.per.sens.bin` and `rate.per.tile`.
#'
#'   When no stratum is usable, `burden` is 0 (`NaN` for
#'   `mean_estimator()`); `negbin_estimator()` also returns 0 when there are
#'   no calls or the fit fails.
#' @family sensitivity and mutation burden
#' @template ai-note
#' @export
#' @examples
#' strat <- data.table::data.table(pred=c(0.2, 0.4, 0.6, 0.8),
#'     npass=c(2, 8, 30, 70), ntotal=c(10, 20, 50, 90),
#'     sens=c(0.2, 0.4, 0.6, 0.78), ncalls=c(1, 3, 6, 10),
#'     n=c(100, 300, 400, 200))
#' set.seed(1)
#' sim_negbin_estimator(strat, n.sims=1000)$burden
#' poisson_estimator(strat)$burden
#' negbin_estimator(strat)$burden
#' mean_estimator(strat)$burden
sim_negbin_estimator <- function(strat.tab, n.sims) {
    # use a negative binomial process to estimate total number of mutations in
    # each sensitivity bin (i.e., number called and number missed(=negbin value))
    # This is usually not a great estimate because of the two conditions below:
    # sens > 0 & ncalls > 0. The areas of the genome with no calls or no sensitivity
    # must be ignored because the negative binomial distribution does not support
    # size=0 or prob=0.
    sims <- rowSums(matrix(apply(strat.tab[sens > 0 & ntotal > 0,.(ncalls, sens)], 1, function(row)
        if (row[1] == 0) {
            rep(0, n.sims)
        } else {
            row[1] + rnbinom(n=n.sims, size=row[1], prob=row[2])
        }
    ), nrow=n.sims))

    list(
        n.sims=n.sims,
        burden=mean(sims),
        mean=mean(sims), median=median(sims),
        ci95=quantile(sims, probs=c(0.025, 0.975)),
        ci.99=quantile(sims, probs=c(0.005, 0.995)),
        sims=sims)
}
#   2. Poisson regression on N_i / S_i ~ sensitivity_i, where S_i is the number
#      of tiles in bin i.  That is, the rate of mutations per tile is being
#      modeled.  The primary assumption is that spatial sensitivity is independent
#      of any spatial bias in mutation distribution.  E.g., in cancer mutations
#      are known to be spatial biased toward (i.e., overrepresented) in closed
#      chromatin regions.
#' @rdname sim_negbin_estimator
#' @export
poisson_estimator <- function(strat.tab) {
    # ntotal > 0: for low depth cells, can have cases where 0 germline sites
    # are within bins with a similar sensitivity prediction.  Leads to sens=NaN.
    data <- strat.tab[sens > 0 & ntotal > 0]
    # glm() cannot fit when no bins are informative (possible in very small
    # analyses). burden=0 matches negbin.estimator and sim.negbin.estimator.
    # TODO: NA is more accurate here (the burden cannot be estimated); change
    # all estimators together.
    if (nrow(data) == 0)
        return(list(model=NULL, burden=0))
    pois.m <- stats::glm(ncalls ~ sens + offset(log(n)),
        data=data,
        family=poisson)

    list(model=pois.m,
        burden=exp(predict(object=pois.m, newdata=data.frame(sens=1, n=sum(strat.tab$n)))))
        # The total extrapolation uses a bin the size of the whole genome (sum(strat.tab$n))
        # with detection sensitivity = 100%.  The rate parameter estimated by the model is
}
#   3. Negative binomial regression on N_i / S_i ~ sensitivity_i.  This is the
#      same model as (2), but with an added overdispersion parameter.
#' @rdname sim_negbin_estimator
#' @export
negbin_estimator <- function(strat.tab) {
    data <- strat.tab[sens > 0 & ntotal > 0]
    # glm.nb fails if all of ncalls=0. glm(family=poisson) does not have this issue
    if (sum(data$ncalls) == 0) {
        negbin.m <- NULL
        burden <- 0
    } else {
        negbin.m <- tryCatch(MASS::glm.nb(ncalls ~ sens + offset(log(n)), data=data),
            error=function(e) { cat(paste("ERROR occurred in MASS::glm.nb (see below), skipping and returning NULL model\n", e) ); return(NULL) })
        burden <- 0
        if (!is.null(negbin.m))
            burden <- exp(predict(object=negbin.m, newdata=data.frame(sens=1, n=sum(strat.tab$n))))
    }
    list(model=negbin.m, burden=burden)
}
#   4. Mean estimator.
#' @rdname sim_negbin_estimator
#' @export
mean_estimator <- function(strat.tab) {
    # Don't use pred=NA, pred=0 or sens=0 bins to estimate the per-tile rate,
    # but do use all bins in the extrapolation (sum(strat.tab$n)).
    rate.per.tile.per.sens.bin <- strat.tab[!is.na(pred) & pred > 0 & sens > 0 & ntotal > 0, ncalls / sens / n]
    rate.per.tile <- mean(rate.per.tile.per.sens.bin)
    list(
        rate.per.tile.per.sens.bin=rate.per.tile.per.sens.bin,
        rate.per.tile=rate.per.tile,
        burden=rate.per.tile*sum(strat.tab$n)
    )
}
#
# N.B. in this context 'major' and 'minor' alleles refer amplification bias:
# the allele that was more amplified as "major" and less amplified is "minor".
# there is no differentiation between VAF>=50% due to sampling noise and
# actual differences in amplification level.

#' Experimental mutation burden estimates from spatial sensitivity
#'
#' Estimates the total somatic mutation burden of one mutation type by the
#' four experimental estimators of [sim_negbin_estimator()], using the
#' spatial sensitivity model. [compute_sensitivity_models()] stores the
#' result in `object@spatial.sensitivity$burden`.
#'
#' The windows are stratified by predicted sensitivity with
#' [stratify_tiles_by_somatic_sensitivity()] for the major allele, the
#' minor allele and both. Each estimator is applied to each table. An
#' additional `equal.burden` estimate is twice the major allele estimate: it
#' assumes the same number of mutations on both alleles, which avoids the
#' noisy low sensitivity on the minor allele. Here "major" and "minor" mean
#' the more and less amplified allele at each position, not the maternal or
#' paternal allele.
#'
#' @inheritParams select_muttype_and_alleletype
#' @param n.sims Number of simulations for [sim_negbin_estimator()].
#' @param random.seed Random seed, set while running.
#' @return A list with `muttype`, `random.seed`, `strat.tabs` (the three
#'   strata tables, named `both`, `maj` and `min`) and one element per
#'   estimator: `sim.negbin.estimates`, `poisson.estimates`,
#'   `negbin.estimates` and `mean.estimates`. Each of these is a list of the
#'   estimator's results for `both`, `maj` and `min`, plus `equal.burden`.
#' @family sensitivity and mutation burden
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' b <- estimate_burden_by_spatial_sensitivity(x, muttype="snv", n.sims=100)
#' b$poisson.estimates$equal.burden
estimate_burden_by_spatial_sensitivity <- function(object, data=object@spatial.sensitivity$data,
     muttype=c('snv', 'indel'), n.sims=1e4, stratify.sensitivity.digits=2, random.seed=0)
{
    withr::local_seed(random.seed)
    muttype <- match.arg(muttype)

    # use the model-assigned sensitivity to every tile in the genome to roughly
    # group the genome by somatic calling sensitivity. once the model's predicted
    # sensitivity is used to create an aggregated region for each sensitivity value,
    # the GERMLINE sites in each region are used to calculate sensitivity.
    allele.types <- c('both', 'maj', 'min')
    strat.tabs <- setNames(lapply(allele.types, function(at) {
        stratify_tiles_by_somatic_sensitivity(
            data=data, muttype=muttype, alleletype=at,
            stratify.sensitivity.digits=stratify.sensitivity.digits)
    }), allele.types)

    # Estimate 1.
    sim.negbin.estimates <- lapply(strat.tabs, sim_negbin_estimator, n.sims=n.sims)
    # Estimate 2
    poisson.estimates <- lapply(strat.tabs, poisson_estimator)
    # Estimate 3
    negbin.estimates <- lapply(strat.tabs, negbin_estimator)
    # Estimate 4
    mean.estimates <- lapply(strat.tabs, mean_estimator)

    # EQUAL-BURDEN ASSUMPTION: with a decent estimate of the number of mutations
    # on the VAF>=50% (major) allele, assume the other allele (diploid assumption,
    # obviously) has the same number of mutations.
    sim.negbin.estimates$equal.burden <- sim.negbin.estimates$maj$burden*2
    poisson.estimates$equal.burden <- poisson.estimates$maj$burden*2
    negbin.estimates$equal.burden <- negbin.estimates$maj$burden*2
    mean.estimates$equal.burden <- mean.estimates$maj$burden*2

    # return the simulations, metadata and some useful precomputed summaries
    list(muttype=muttype, random.seed=random.seed,
        strat.tabs=strat.tabs,
        sim.negbin.estimates=sim.negbin.estimates,
        poisson.estimates=poisson.estimates,
        negbin.estimates=negbin.estimates,
        mean.estimates=mean.estimates)
}


#' Compare the experimental and standard mutation burden estimates
#'
#' `experimental_mutburden_estimators()` collects the burden estimates of
#' the experimental spatial sensitivity estimators stored in a
#' [SCAN2][SCAN2-class] object. `compare_mutburden_estimators()` puts them
#' next to the standard SCAN2 burden from [mutburden()].
#'
#' The experimental estimates are those computed by
#' [estimate_burden_by_spatial_sensitivity()] during
#' [compute_sensitivity_models()]; see [sim_negbin_estimator()] for the
#' methods. The standard estimate applies to both alleles, so its `maj`,
#' `min` and `equal.assumption` entries are `NA`.
#'
#' @param object A [SCAN2][SCAN2-class] object on which
#'   [compute_sensitivity_models()] has been run.
#' @param muttype `"snv"` or `"indel"`. For `compare_mutburden_estimators()`,
#'   one or both.
#' @param estimators Names of the estimators to report.
#' @return `experimental_mutburden_estimators()`: a matrix with one column
#'   per estimator and rows `maj`, `min`, `both` and `equal.assumption`.
#'   `compare_mutburden_estimators()`: a named list with one matrix per
#'   `muttype`, with a row `original.estimator` and one row per
#'   experimental estimator, rounded to one decimal.
#' @family sensitivity and mutation burden
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' experimental_mutburden_estimators(x, "snv")
#' compare_mutburden_estimators(x)
experimental_mutburden_estimators <- function(object, muttype, estimators=c('sim.negbin.estimates', 'poisson.estimates', 'negbin.estimates', 'mean.estimates')) {
    sapply(object@spatial.sensitivity$burden[[muttype]][estimators], function(x)
        c(maj=x$maj$burden, min=x$min$burden, both=x$both$burden, equal.assumption=x$equal.burden))
}


#' @rdname experimental_mutburden_estimators
#' @export
compare_mutburden_estimators <- function(object, muttype=c('snv', 'indel')) {
    muttype <- match.arg(muttype, several.ok=TRUE)

    setNames(lapply(muttype, function(mt) {
        original.estimator <- c(maj=NA, min=NA, both=mutburden(object, mt)[[1]], equal.assumption=NA)
        spatial.estimators <- experimental_mutburden_estimators(object, mt)
        round(rbind(original.estimator, t(spatial.estimators)), 1)
    }), muttype)
}


# sites should be filtered for training.site==TRUE and one muttype
# N.B. allele balance is probably a better indicator of underlying
# amplification imbalance than VAF.

#' Count germline training sites and somatic calls per window
#'
#' Counts sites in each sensitivity window, in total and split by major
#' (VAF of at least 0.5) and minor (VAF below 0.5) allele.
#' `count_germline_sites_for_sens()` counts germline training sites and
#' those that pass calling; `count_somatic_sites_for_sens()` counts somatic
#' calls. [add_sensitivity_covariates()] uses them to build the sensitivity
#' window table.
#'
#' A site is counted in every window it overlaps. Both also give a rolling
#' sum of the total count over neighboring windows, which quantifies how much
#' nearby data the AB model has. It uses [stats::filter()] with
#' `2 * neighborhood.tiles` weights, so the sum for a window covers the
#' `neighborhood.tiles - 1` windows before it, itself and the
#' `neighborhood.tiles` windows after it; it is `NA` near the ends of the
#' table. VAF
#' is used to split alleles, though allele balance is probably a better
#' indicator of amplification imbalance.
#'
#' @param grs [GenomicRanges::GRanges] of windows, in genome order.
#' @param sites A [data.table::data.table] of sites with columns `chr`,
#'   `pos` and `af`, and for `count_germline_sites_for_sens()` also
#'   `training.pass`. Filter it to one mutation type first, and to training
#'   sites (germline) or passing calls (somatic).
#' @param seqinfo The genome's [GenomeInfoDb::Seqinfo], as from
#'   [genome_string_to_seqinfo_object()].
#' @param neighborhood.tiles Size of the neighborhood for the rolling sum, in
#'   windows on each side.
#' @return A [data.table::data.table] with one row per window.
#'   `count_germline_sites_for_sens()`: columns `n.training`,
#'   `n.training.maj`, `n.training.min`, `n.training.passed`,
#'   `n.training.passed.maj`, `n.training.passed.min` and
#'   `n.training.neighborhood`. `count_somatic_sites_for_sens()`: `n.calls`,
#'   `n.calls.maj`, `n.calls.min` and `n.neighborhood`.
#' @family sensitivity and mutation burden
#' @template ai-note
#' @export
#' @examples
#' sqi <- genome_string_to_seqinfo_object("hs37d5")
#' windows <- GenomicRanges::GRanges("22",
#'     IRanges::IRanges(start=c(1, 1001, 2001, 3001), width=1000), seqinfo=sqi)
#' sites <- data.table::data.table(chr="22", pos=c(10L, 500L, 1500L, 2600L, 2700L),
#'     af=c(0.6, 0.3, 0.5, 0.1, 0.9), training.pass=c(TRUE, FALSE, TRUE, TRUE, FALSE))
#' count_germline_sites_for_sens(windows, sites, sqi, neighborhood.tiles=1)
#' count_somatic_sites_for_sens(windows, sites, sqi, neighborhood.tiles=1)
count_germline_sites_for_sens <- function(grs, sites, seqinfo, neighborhood.tiles) {
    sites_to_gr <- function(sites) {
        GenomicRanges::GRanges(seqnames=sites$chr,
                ranges=IRanges::IRanges(start=sites$pos, width=1),
                seqinfo=seqinfo)
    }
    ret <- data.table::data.table(
        n.training=IRanges::countOverlaps(grs,
            sites_to_gr(sites)),
        n.training.maj=IRanges::countOverlaps(grs,
            sites_to_gr(sites[af >= 0.5])),
        n.training.min=IRanges::countOverlaps(grs,
            sites_to_gr(sites[af < 0.5])),
        n.training.passed=IRanges::countOverlaps(grs,
            sites_to_gr(sites[training.pass == TRUE])),
        n.training.passed.maj=IRanges::countOverlaps(grs,
            sites_to_gr(sites[training.pass == TRUE & af >= 0.5])),
        n.training.passed.min=IRanges::countOverlaps(grs,
            sites_to_gr(sites[training.pass == TRUE & af < 0.5])))
    ret[, n.training.neighborhood :=
        as.integer(stats::filter(n.training, filter=rep(1, 2*neighborhood.tiles), sides=2))]
    ret
}


# should really reuse above code. oh well.
#' @rdname count_germline_sites_for_sens
#' @export
count_somatic_sites_for_sens <- function(grs, sites, seqinfo, neighborhood.tiles) {
    sites_to_gr <- function(sites) {
        GenomicRanges::GRanges(seqnames=sites$chr,
                ranges=IRanges::IRanges(start=sites$pos, width=1),
                seqinfo=seqinfo)
    }
    ret <- data.table::data.table(
        n.calls=IRanges::countOverlaps(grs, sites_to_gr(sites)),
        n.calls.maj=IRanges::countOverlaps(grs, sites_to_gr(sites[af >= 0.5])),
        n.calls.min=IRanges::countOverlaps(grs, sites_to_gr(sites[af < 0.5])))
    ret[, n.neighborhood :=
        as.integer(stats::filter(n.calls, filter=rep(1, 2*neighborhood.tiles), sides=2))]
    ret
}
