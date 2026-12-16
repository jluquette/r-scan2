#' Extrapolate genome-wide somatic mutation burdens
#'
#' Estimates how many somatic SNVs and indels the cell carries genome-wide,
#' by correcting the number of calls for calling sensitivity and scaling up
#' from the bases that could be analyzed to the whole genome. This is a step
#' of the SCAN2 pipeline, run after [call_mutations()] and
#' [digest_depth_profile()]; read the result with [mutburden()].
#' `compute_mutburden_helper()` does the calculation for one set of
#' chromosomes from plain tables.
#'
#' Sensitivity depends on sequencing depth, so the estimate uses a trimmed
#' approach. The depths of the resampled germline training sites are split
#' into quartiles; the lowest 25% (low sensitivity) and highest 25% (high
#' sensitivity) are set aside and the "middle 50%" is used. Within each
#' depth group:
#'
#' * sensitivity is the fraction of resampled germline het sites with bulk
#'   depth at least `min.bulk.dp` that pass calling (`training.pass`);
#' * `callable.burden` is the number of passing somatic calls divided by
#'   that sensitivity;
#' * `callable.bp` is the number of bases in that single cell depth group
#'   with bulk depth at least `min.bulk.dp`, from the depth table;
#' * the rate per haploid Gbp is `callable.burden / callable.bp * 1e9 /
#'   copy.number`, and `burden` is that rate times `dna.content.gbp`.
#'
#' Only resampled training sites are used for sensitivity because germline
#' hets are, on average, closer to other hets than somatic candidates are,
#' which gives them better allele balance estimates and would overestimate
#' sensitivity. The quartiles are taken over all resampled training sites,
#' before the single cell and bulk minimum depth filters. Raising those
#' minimums above the upper quartile therefore drives sensitivity in the
#' middle 50% to 0. Germline hets and somatic mutations are affected
#' equally by the depth filters, so the estimate stays valid otherwise.
#'
#' Autosomes are treated as diploid. Each sex chromosome is estimated
#' separately, as haploid in a male and diploid in a female, using its own
#' depth table and its length in the genome's Seqinfo. In a female, chrY
#' is not removed; ignore its estimate. The burden is invalid if the bulk
#' filters allow clonal mutations (`max.bulk.alt > 0`, or `max.bulk.af` or
#' `max.bulk.binom.prob` strictly between 0 and 1); a warning is given and
#' `unsupported.filters` is `TRUE`.
#'
#' @section Warning:
#' The minimum depth filters (`min.sc.dp`, `min.bulk.dp`) are not used to
#' define the depth quartiles: these are always taken over all resampled
#' training sites. If the minimums are raised too far (above the upper
#' quartile of single cell depth at those sites), they exclude every site in
#' the middle 50%, sensitivity there drops to 0 and the burden is
#' meaningless (a division by 0). This has caused problems in real
#' analyses. When changing the depth filters, check the `callable.sens` and
#' `callable.bp` of the middle 50% in the result.
#'
#' @param object A [SCAN2][SCAN2-class] object on which [call_mutations()]
#'   and [digest_depth_profile()] have been run.
#' @param dna.content.gbp Size, in billions of base pairs, of the genome to
#'   extrapolate autosomal burdens to. Defaults to the diploid autosomal size
#'   from [get_gbp_by_genome()].
#' @param germline A [data.table::data.table] of resampled germline training
#'   sites with columns `dp` (single cell depth), `bulk.dp` and
#'   `training.pass` (whether the site would be called).
#' @param somatic A [data.table::data.table] of called somatic mutations
#'   with columns `dp`, `bulk.dp` and `pass`.
#' @param sfp Static filter parameters for one mutation type, as in
#'   `object@static.filter.params$snv`. Uses `min.bulk.dp`, `max.bulk.alt`,
#'   `max.bulk.af` and `max.bulk.binom.prob`.
#' @param dptab Joint depth table: a matrix of base counts whose rows are
#'   single cell depths and columns bulk depths, both starting at 0, as
#'   made by [digest_depth_2sample()].
#' @param copy.number Number of copies of the chromosomes (2 for autosomes).
#' @param dna.content.gbp DNA content to extrapolate to, in billions of base
#'   pairs: the region's length times `copy.number`, so the burden is per
#'   cell.
#' @return `compute_mutburden()` returns `object` with its `mutburden` slot
#'   set: a list with elements `snv` and `indel`, each a list of
#'   `pre.genotyping.burden` (the upper bound on true mutations among the
#'   candidates, from [compute_fdr_prior_data_for_candidates()]),
#'   `autosome.chroms`, `autosomal` (a table from
#'   `compute_mutburden_helper()`) and `sex` (a list of such tables, one per
#'   sex chromosome in the analysis).
#'
#'   `compute_mutburden_helper()` returns a data.frame with one row per depth
#'   group: lowest 25%, middle 50% (the estimate to use) and highest 25%.
#'   Columns are `ncalls`, `callable.sens`, `callable.bp`,
#'   `callable.burden`, `copy.number`, `rate.per.gb` (mutations per haploid
#'   Gbp), `burden`, `somatic.sens` (all calls divided by `burden`),
#'   `unsupported.filters` and `reason`. When there are fewer than 100
#'   germline sites, or the depth quartiles are not distinct (usually because
#'   over 25% of sites have depth 0), the estimates are `NA`, a warning is
#'   given and `reason` says why.
#' @seealso [mutburden()] to read the estimates.
#' @family scan2 objects: building and pipeline steps
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' # The tiny example has only 56 resampled germline sites, too few for an
#' # estimate: the burdens are NA and compute_mutburden() warns.
#' x <- suppressWarnings(compute_mutburden(x))
#' x@mutburden$snv$autosomal
#'
#' # The calculation on simulated tables
#' set.seed(1)
#' germ <- data.table::data.table(dp=rpois(1000, 30), bulk.dp=rpois(1000, 30))
#' germ[, training.pass := runif(.N) < 0.4]
#' som <- data.table::data.table(dp=rpois(50, 30), bulk.dp=40, pass=TRUE)
#' dptab <- matrix(1e6, nrow=101, ncol=101, dimnames=list(0:100, 0:100))
#' sfp <- list(min.bulk.dp=11, max.bulk.alt=0, max.bulk.af=1, max.bulk.binom.prob=1)
#' compute_mutburden_helper(germ, som, sfp, dptab, copy.number=2, dna.content.gbp=5.845)
setGeneric("compute_mutburden", function(object, dna.content.gbp=get_gbp_by_genome(object))
        standardGeneric("compute_mutburden"))
#' @rdname compute_mutburden
setMethod("compute_mutburden", "SCAN2", function(object, dna.content.gbp=get_gbp_by_genome(object)) {
    # Mutation burdens for autosomes and sex chromosomes are computed
    # separately since it is unclear whether sex chromosomes should
    # have the same mutation rate as autosomes. E.g., the sequestration
    # of X chromosomes into Barr bodies could plausibly affect their
    # mutation rates.
    #
    # IMPORTANT!! Assumes male X, Y are haploid and female X is diploid.
    # One day, this could be better handled by copy number prediction.
    check_slots(object, c('call.mutations', 'depth.profile'))

    autosome.names <- get_autosomes(object)
    sex.chrom.names <- get_sex_chroms(object)

    muttypes <- c('snv', 'indel')
    object@mutburden <- setNames(lapply(muttypes, function(mt) {
        # only use resampled training sites to estimate sensitivity because
        # hSNPs in general are closer to other hSNPs than somatic candidates are
        # to hSNPs, leading to better local allele balance estimates.  Without
        # correction, this would overestimate sensitivity.

        # autosome burden
        ret.auto <- compute_mutburden_helper(
            germline=object@gatk[chr %in% autosome.names & resampled.training.site == TRUE & muttype == mt, .(dp, bulk.dp, training.pass)],
            somatic=object@gatk[chr %in% autosome.names & pass == TRUE & muttype == mt, .(dp, bulk.dp, pass)],
            sfp=object@static.filter.params[[mt]],
            dptab=object@depth.profile$dptab,
            copy.number=2,
            dna.content.gbp=dna.content.gbp)   # both autosome copies: the burden is per cell

        # sex chromosome burden
        # each sex chromosome is analyzed separately. for females, there is a ploidy
        # difference; for males, chrY seems to be very poorly aligned (number of hom.
        # SNPs is very low even though all germline SNPs should be hom.; there are
        # many-fold more "heterozygous" germline SNPs, indicative of artifactual
        # alignments.
        sex.copy.number <- ifelse(object@sex == 'male', 1, 2)
        # N.B. rely on users to ignore chrY in females to invalidate mutburden rather than
        # adjusting copy number.
        ret.sex <- setNames(lapply(sex.chrom.names, function(sex.chrom) {
            compute_mutburden_helper(
                germline=object@gatk[chr == sex.chrom & resampled.training.site == TRUE & muttype == mt, .(dp, bulk.dp, training.pass)],
                somatic=object@gatk[chr == sex.chrom & pass == TRUE & muttype == mt, .(dp, bulk.dp, pass)],
                sfp=object@static.filter.params[[mt]],
                dptab=object@depth.profile$dptabs.sex[[sex.chrom]],
                copy.number=sex.copy.number,
                # seqlengths are for one copy; multiply by the copies in this cell
                dna.content.gbp=sex.copy.number * seqlengths(object@genome.seqinfo[sex.chrom])/1e9)
        }), sex.chrom.names)

        # Add the estimate based only on comparing VAF distns of germline
        # sites and candidate somatics for comparison.  This estimate is often
        # surprisingly close to the final estimate based on calls and sensitivity.
        # N.B.: burden[2] is the maximum burden; the minimum burden [1] is almost always ~0
        list(pre.genotyping.burden=object@fdr.prior.data[[mt]]$burden[2],
            autosome.chroms=autosome.names,
            autosomal=ret.auto,
            sex=ret.sex)
    }), muttypes)

    object
})


#' @rdname compute_mutburden
#' @export
compute_mutburden_helper <- function(germline, somatic, sfp, dptab, copy.number, dna.content.gbp) {
    # SCAN2 somatic calling sensitivity changes with sequencing depth. This
    # mutation burden calculation takes a very rough, trimmed mean approach to
    # limit the extent of depth-driven differences in sensitivity. To do this,
    # we simply exclude the 25% of the genome with the least depth (i.e.,
    # first quartile Q1), which has low sensitivity, and the 25% of the genome
    # with the highest depth (i.e., fourth quartile, Q4), which has high sens.
    # After excluding Q1 and Q4, we are left with the "middle 50%". Within that
    # restricted region, sensitivity varies less than it would if Q1 and Q4 were
    # included. As such, the average somatic sensitivity in the middle 50% is
    # more stable and likely to produce a more robust total extrapolation.
    #
    # This implementation contains a notably counterintuitive detail:
    #
    # The minimum depth requirement parameters (like --min-sc-dp, --min-bulk-dp)
    # are not used when determining the "middle 50%" of the depth distribution.
    # This depth distribution is always calculated using all resampled training
    # sites of the appropriate mutation type (snv or indel).
    #
    # Once the definition of the "middle 50%" is determined, then the
    # minimum depth requirement parameters are used when calculating somatic and
    # germline variant sensitivity.  This has the odd effect that if the min
    # depth parameters are increased too much (say, beyond Q3 of the depth distn
    # of resampled germline variants), then the sensitivity drops to 0 because
    # the min depth params exclude all sites in the middle 50%.
    #
    # The most confusing part of all of this is that the number of basepairs in
    # the middle 50% are called "callable.bp"; however, they are not actually
    # "callable" if the min depth reqs exclude them.
    #
    # Despite this, the calculation remains correct because het germline variants
    # and somatic mutations are equally affected by the min depth reqs. So if
    # parts of the middle 50% are excluded by min depth reqs, this will be
    # reflected in the sensitivity estimates.
    # The work is split in two so that vary_target_fdr() can do the part
    # that depends only on the germline depths once and the rest per target
    # FDR: compute_mutburden_prep() and compute_mutburden_finish().
    compute_mutburden_finish(
        prep=compute_mutburden_prep(germline.dp=germline$dp, germline.bulk.dp=germline$bulk.dp,
            sfp=sfp, dptab=dptab),
        somatic.dp=somatic$dp, somatic.pass=somatic$pass, training.pass=germline$training.pass,
        sfp=sfp, copy.number=copy.number, dna.content.gbp=dna.content.gbp)
}


# The part of compute_mutburden_helper() that depends only on the germline
# sites' depths (and the depth table): the depth quartiles, the germline
# sites of each quartile that meet the bulk depth minimum and the callable
# base pairs.
compute_mutburden_prep <- function(germline.dp, germline.bulk.dp, sfp, dptab) {
    # these computations rely on there being a reasonably large number
    # of germline sites tested. even 100 is very few; we expect more like
    # 100,000.
    if (length(germline.dp) < 100)
        return(list(status='few', n=length(germline.dp)))

    # (single cell  x  bulk) depth table
    dptab <- dptab[seq_len(min(max(germline.dp)+1, nrow(dptab))),]

    # Break data into 4 quantiles based on depth, use the middle 2 (i.e.,
    # middle 50%) to reduce noise caused by very low and very high depth.
    q=4
    qstouse <- c(1,2,4)
    qbreaks <- quantile(germline.dp, prob=0:q/q)
    if (length(unique(qbreaks)) != q+1)
        return(list(status='noq', qbreaks=qbreaks))

    # germline sites use germline-based depth quantiles
    germline.dpq <- cut(germline.dp, qbreaks, include.lowest=TRUE, labels=FALSE)
    germline.dpq[germline.dpq == 3] <- 2L

    # select the subset of the depth profile passing the bulk depth requirement
    # cut down dptab to the max value in g$dp (+1 because 1 corresponds to dp=0)
    rowqs <- cut(0:(nrow(dptab)-1), qbreaks, include.lowest=TRUE, labels=FALSE)
    rowqs[rowqs==3] <- 2

    list(status='ok', qbreaks=qbreaks,
        # the germline sites whose training.pass gives each quartile's sensitivity
        sens.idx=lapply(qstouse, function(q) which(germline.bulk.dp >= sfp$min.bulk.dp & germline.dpq == q)),
        callable.bp=sapply(split(dptab[,-(1:sfp$min.bulk.dp)], rowqs), sum))
}


# The rest of compute_mutburden_helper(): counts the somatic calls (dp, pass)
# per depth quartile and the germline sensitivity (training.pass, in the
# order of the germline sites given to compute_mutburden_prep()), and
# extrapolates the burden.
compute_mutburden_finish <- function(prep, somatic.dp, somatic.pass, training.pass, sfp, copy.number, dna.content.gbp) {
    reason <- ''

    if (prep$status == 'few') {
        warning(paste('only', prep$n, 'resampled germline sites were detected; aborting genome-wide extrapolation. Typical whole-genome experiments include ~10-100,000 germline sites'))
        reason <- paste0('insufficient germline sites (', prep$n, ')')
        ret <- data.frame(
            ncalls=NA,
            callable.sens=NA,
        callable.bp=NA
        )[c(1,1,1),]  # repeat row 1 3 times
    } else {
        q=4
        qstouse <- c(1,2,4)
        if (prep$status == 'noq') {
            ncalls <- rep(NA, 3)
            callable.sens <- rep(NA, 3)
            callable.bp <- rep(NA, 3)
            reason <- paste0('could not create ', q, ' depth quantiles on germline sites; likely >25% of germline sites have depth=0')
            warning(paste('could not derive unique breakpoints for quartiles of sequencing depth at germline hSNPs.  this usually indicates that sequencing depth is heavily skewed toward low depths (typically DP=0)\ngot qbreaks = ', deparse(prep$qbreaks)))
        } else {
            # somatic also uses germline-based depth quantiles
            somatic.dpq <- cut(somatic.dp, prep$qbreaks, include.lowest=TRUE, labels=FALSE)
            somatic.dpq[somatic.dpq == 3] <- 2L

            # per quartile, not table(): the somatic calls (often only a few
            # indels) need not span all depth quantiles
            ncalls <- sapply(qstouse, function(q) sum(somatic.pass[somatic.dpq %in% q], na.rm=TRUE))
            callable.bp <- prep$callable.bp
            callable.sens <- sapply(prep$sens.idx, function(idx) mean(training.pass[idx], na.rm=TRUE))
        }

        # this data.frame has 1 row for each quantile. the second row (=middle 50%)
        # is ultimately what we're interested in, but having the other calculations
        # around can also be interesting.
        ret <- data.frame(ncalls=ncalls, callable.sens=callable.sens, callable.bp=callable.bp)
    }

    # "callable" means:
    # Sensitivity estimates only from germline training sites with the same
    # depth cutoffs as somatic candidates. Detailed depth tables will be used
    # to ensure extrapolation to the rest of the genome is equitable.
    ret$callable.burden <- ret$ncalls / ret$callable.sens
    # the number of somatic mutations available to call depends on how many copies
    # of the DNA are there to be mutated/analyzed.
    ret$copy.number <- copy.number
    # dividing by copy.number (i.e., 2 for autosomes) converts the rate to haploid gb. 
    ret$rate.per.gb <- ret$callable.burden / ret$callable.bp * 1e9/copy.number
    ret$burden <- ret$rate.per.gb * dna.content.gbp
    ret$somatic.sens <- sum(ret$ncalls) / ret$burden

    ret$unsupported.filters <- sfp$max.bulk.alt > 0 |
        # these filters are set to 1 by default, which means they do nothing and
        # rely entirely on max.bulk.alt, which matches older version behavior.
        (sfp$max.bulk.af < 1 & sfp$max.bulk.af > 0) |
        (sfp$max.bulk.binom.prob < 1 & sfp$max.bulk.binom.prob > 0)

    if (any(ret$unsupported.filters)) {
        reason <- 'unsupported bulk filters, any of: max_bulk_alt, max_bulk_af or max_bulk_binom_prob'
        warning('mutation burdens must be extrapolated on autosomes and without clonal mutations (i.e., max.bulk.alt=0 and max.bulk.af=0)! burdens will be estimated, but they are invalid')
    }

    ret$reason <- reason
    ret
}
