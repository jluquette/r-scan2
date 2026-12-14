# Retrieve the "high quality" mutations used to build the true mutation
# signature.  Nothing special here, this function just makes it easier
# to have a consistent definition for high quality mutations across the
# package code.

#' High quality mutations for building the true mutation signature
#'
#' Returns the VAF-based passing calls of one mutation type. Signature
#' rescue builds the spectrum of true mutations from these, so this function
#' keeps that definition the same everywhere in scan2.
#'
#' @param gatk A [data.table::data.table] of sites with columns `muttype`
#'   and `pass`, such as `data(x)` for a [SCAN2][SCAN2-class] object `x`.
#' @param muttype `"snv"` or `"indel"`.
#' @return The rows of `gatk` with `muttype` equal to `muttype` and
#'   `pass == TRUE` (possibly none).
#' @family mutation signatures and signature-based rescue
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' nrow(get_high_quality_mutations(data(x), muttype="snv"))  # none in the tiny example
get_high_quality_mutations <- function(gatk, muttype=c('snv', 'indel')) {
    mt <- match.arg(muttype)
    gatk[muttype == mt & pass == TRUE]
}


# SCAN2 mutation signature rescue is only applied to sites that would
# pass normally if target.fdr=0.5 (i.e., 50% false discovery rate, which
# is very high; recommended target.fdr is 0.01 (1%)).

#' Candidate sites for mutation signature rescue
#'
#' Reduces a site table to the small set of sites that signature rescue
#' considers, and labels each with the reasons it was not called.
#'
#' Rescue only applies to sites that pass the static filters and would pass
#' at a target FDR of 50% (`lysis.fdr` and `mda.fdr` both at most 0.5); the
#' recommended target FDR is 1%. The filter reasons are computed by
#' [compute_filter_reasons()] at `target.fdr`.
#'
#' @param gatk A [data.table::data.table] of sites, such as `data(x)` for a
#'   [SCAN2][SCAN2-class] object `x`, with the static filter, FDR and test
#'   columns.
#' @param target.fdr Target FDR used to compute the filter reasons.
#' @return A new [data.table::data.table] of the selected rows of `gatk`,
#'   with an added column `filter.reasons`.
#' @family mutation signatures and signature-based rescue
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' r <- reduce_table(data(x), target.fdr=0.01)
#' table(r$filter.reasons)
reduce_table <- function(gatk, target.fdr) {
    # Filtering with these criteria produces a very small table, so the
    # copy created here is no big deal.
    ret <- gatk[static.filter & lysis.fdr <= 0.5 & mda.fdr <= 0.5]
    ret[, filter.reasons := compute_filter_reasons(ret, target.fdr=target.fdr, simple.filters=FALSE)]
    ret
}


# Modifies 'gatk' by reference.
#
# N.B. there are currently no reasons to separate SNVs and indels here
# because the various test columns already incoporate differences in
# calling parameters.
#
# simple.filters - 100-fold faster than full filters. Notably, simple.filters=TRUE
#   selects just one arbitrary filter when many might apply; simple.filters=FALSED
#   produces a ';'-separated list of all applicable filters.

#' Reasons each site was or was not called
#'
#' Gives each site a label of why it was called or filtered, such as `PASS`,
#' `RESCUE`, `dbsnp` or `pre.amplification.artifact`. These are the FILTER
#' values written to VCF files, and the basis for choosing signature rescue
#' candidates.
#'
#' With `simple.filters=FALSE`, every failing test is listed, separated by
#' `;`. A test whose value is `NA` (e.g. many tests when depth is 0, or the
#' cross-sample filter for sites not in the panel) counts as failed. This is
#' slow: about 10 minutes and a lot of memory for a complete table.
#'
#' With `simple.filters=TRUE`, about 100 times faster, only the first
#' applicable label is given, in the order `PASS`, `RESCUE`,
#' `cross.sample.filter`, `hard.filters` (any static filter),
#' `pre.amplification.artifact`, `amplification.artifact`, `abc`, else `.`.
#'
#' The labels are:
#'
#' | Label | Meaning |
#' |---|---|
#' | `PASS` | VAF-based passing call (no signature information used) |
#' | `RESCUE` | Passing call found by signature-based rescue; may be biased toward particular signatures |
#' | `abc` | Fails the allele balance consistency test |
#' | `pre.amplification.artifact` | Consistent with an artifact in DNA before amplification (VAF of about AF/2); `lysis.fdr` above the target |
#' | `amplification.artifact` | Consistent with an artifact in the first round of amplification (about AF/4); `mda.fdr` above the target |
#' | `hard.filters` | Some static filter failed (`simple.filters=TRUE` only) |
#' | `cigar.id` | Excess CIGAR insertion/deletion operations compared to bulk |
#' | `cigar.hs` | Excess CIGAR soft/hard clipping compared to bulk |
#' | `bulk.lowmq` | Low mapping quality supporting reads in bulk |
#' | `min.dp` | Too little depth in the single cell |
#' | `min.sc.alt` | Too few supporting reads in the single cell |
#' | `max.bulk.alt` | Too many supporting reads in bulk |
#' | `max.bulk.af` | VAF too high in bulk |
#' | `max.bulk.binom.prob` | Probability of a bulk heterozygote too high |
#' | `cross.sample.filter` | Recurrent in the cross-sample panel (only indels are filtered) |
#' | `dbsnp` | In dbSNP: likely a germline variant missed in bulk |
#'
#' @param gatk A [data.table::data.table] of sites with the test, FDR and
#'   `pass` columns, such as `data(x)` for a [SCAN2][SCAN2-class] object `x`.
#'   The `RESCUE` label is used only if a `rescue` column exists.
#' @param target.fdr Target FDR to compare `lysis.fdr` and `mda.fdr` with.
#' @param simple.filters If `TRUE`, give one label per site (fast); if
#'   `FALSE`, all applicable labels.
#' @param return.filter.descriptions If `TRUE`, return the named vector of
#'   label descriptions instead; the other arguments are ignored.
#' @return A character vector with one entry per row of `gatk`. With
#'   `simple.filters=FALSE`, a passing site's string starts with `PASS` and
#'   a site failing nothing is `""`. With `return.filter.descriptions=TRUE`,
#'   a named character vector of descriptions.
#' @family mutation signatures and signature-based rescue
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' compute_filter_reasons(data(x)[1:5], target.fdr=0.01)
#' compute_filter_reasons(data(x)[1:5], target.fdr=0.01, simple.filters=TRUE)
#' names(compute_filter_reasons(return.filter.descriptions=TRUE))
compute_filter_reasons <- function(gatk, target.fdr, simple.filters=FALSE, return.filter.descriptions=FALSE) {
    filter.descriptions <- c(
        PASS='VAF-based passing call (i.e., no mutation signature information was used)',
        RESCUE='A passing mutation call, but detected using mutation signature-based rescue. These mutation calls may be biased for particular signatures and should be handled appropriately.',
        abc='Allele balance consistency test.',
        pre.amplification.artifact='Consistent with the expected VAF of an artifact in DNA prior to amplification (AF/2).',
        amplification.artifact='Consistent with the expected VAF of an artifact in the first round of amplification (AF/4).',
        hard.filters='Unspecified hard filter, only used when simple.filters=TRUE.',
        cigar.id='Excessive CIGAR I/D operations compared to bulk.',
        cigar.hs='Excessive CIGAR S/H operations compared to bulk.',
        bulk.lowmq='Low mapping quality mutation supporting reads detected in bulk.',
        min.dp='Insufficient sequencing depth (--{snv,indel}-min-sc-dp) in single cell.',
        min.sc.alt='Insufficient mutation supporting reads (--{snv,indel}-min-sc-alt) in single cell.',
        max.bulk.alt='Excessive mutation supporting reads (--{snv,indel}-max-bulk-alt) in bulk',
        max.bulk.af='Excessive VAF (--{snv,indel}-max-bulk-af) in bulk',
        max.bulk.binom.prob='Probability of heterozygote too high (--{snv,indel}-max-bulk-binom.prob) in bulk',
        cross.sample.filter='Recurrent artifact observed too frequently in cross-sample panel (--cross-sample-panel). Currently, only indels are are filtered against the panel.',
        dbsnp='Present in dbSNP, likely germline variant missed by bulk.')

    if (return.filter.descriptions)
        return(filter.descriptions)

    if (simple.filters) {
        # Only if rescue has been run
        rescue <- rep(FALSE, nrow(gatk))
        if ('rescue' %in% colnames(gatk))
            rescue <- gatk$rescue

        filter.reasons <- ifelse(!is.na(gatk$pass) & gatk$pass, 'PASS',
            ifelse(!is.na(rescue) & rescue, 'RESCUE',
                ifelse(is.na(gatk$csf.test) | gatk$csf.test == FALSE, 'cross.sample.filter', 
                    ifelse(is.na(gatk$static.filter) | gatk$static.filter == FALSE, 'hard.filters', 
                        ifelse(is.na(gatk$lysis.fdr) | gatk$lysis.fdr > target.fdr, 'pre.amplification.artifact',
                            ifelse(!is.na(gatk$mda.fdr) | gatk$mda.fdr > target.fdr, 'amplification.artifact',
                                ifelse(!is.na(gatk$abc.test) & gatk$abc.test == 'FALSE', 'abc', '.')))))))
    } else {
        # The full filter string is extremely slow to compute and requires a
        # suprising amount of RAM: ~10min.
        m <- gatk[, .(PASS=ifelse(pass, 'PASS', ''),
            pre.amplification.artifact=ifelse(!is.na(lysis.fdr) & lysis.fdr <= target.fdr, '', 'pre.amplification.artifact'),
            amplification.artifact=ifelse(!is.na(mda.fdr) & mda.fdr <= target.fdr, '', 'amplification.artifact'),
            abc=ifelse(abc.test, '', 'abc'),
            cigar.id=ifelse(cigar.id.test, '', 'cigar.id'),
            cigar.hs=ifelse(cigar.hs.test, '', 'cigar.hs'),
            bulk.lowmq=ifelse(lowmq.test, '', 'bulk.lowmq'),
            min.dp=ifelse(dp.test, '', 'min.dp'),
            min.sc.alt=ifelse(min.sc.alt.test, '', 'min.sc.alt'),
            max.bulk.alt=ifelse(max.bulk.alt.test, '', 'max.bulk.alt'),
            max.bulk.af=ifelse(max.bulk.af.test, '', 'max.bulk.af'),
            max.bulk.binom.prob=ifelse(max.bulk.binom.prob.test, '', 'max.bulk.binom.prob'),
            cross.sample.filter=ifelse(csf.test, '', 'cross.sample.filter'),
            dbsnp=ifelse(dbsnp.test, '', 'dbsnp'))]

        # Only if rescue has been run
        if ('rescue' %in% colnames(gatk))
            m$RESCUE <- ifelse(gatk$rescue, 'RESCUE', '')

        # some tests can be NA - e.g., many tests when dp=0, cross-sample filter test when
        # the site is not in the panel, etc.  these tests should be considered to
        # have failed when NA.
        m[is.na(m)] <- ''

        # This is excruciatingly slow. ~10 minutes for a complete GATK table
        filter.reasons <-
            apply(m, 1, function(row) paste(row[nzchar(row)], collapse=';'))
    }

    filter.reasons
}


#' Rescue mutations in one cell by mutation signature
#'
#' Rescues candidate mutations of one type in a [SCAN2][SCAN2-class] object
#' whose only reason for failing was a likely pre-amplification artifact,
#' when their mutation channel is much more typical of true mutations than of
#' artifacts. [mutsig_rescue()] runs it on many cells with a shared true
#' signature.
#'
#' The candidates are the sites from [reduce_table()] whose filter reason is
#' exactly `pre.amplification.artifact`. Their spectrum is fit as a mix of
#' `true.sig` and `artifact.sig` by [get_sig_score()], which gives each
#' channel a log10 ratio of artifact to true probability. For each
#' candidate, `rweight = 10^-ratio` of its channel, and the FDR is
#' recomputed as
#' `rescue.fdr = lysis.pv / (lysis.pv + lysis.beta * rweight * nt/na)`.
#' Candidates not already passing with `rescue.fdr <= rescue.target.fdr`
#' are rescued.
#'
#' The columns `rescue.candidate`, `rweight`, `rescue.fdr` and `rescue` of
#' `object@gatk` are updated by reference: since the table can be 2.5-3 GB,
#' it is not copied. Finally the signature homogeneity test
#' ([sig_homogeneity_test()]) of the cell's passing calls against
#' `true.sig` is run.
#'
#' @param object A [SCAN2][SCAN2-class] object with called mutations. Its
#'   `gatk` table is modified by reference. `summary.SCAN2` objects are not
#'   supported.
#' @param artifact.sig Artifact signature: a probability vector over the
#'   SBS96 (SNV) or ID83 (indel) channels, named like the levels of
#'   [sbs96()] or [id83()], e.g. the `snv.artifact.signature.v3` data set.
#' @param true.sig Signature of true mutations, in the same format, e.g.
#'   `as_spectrum(sbs96(mutsigs))` of high quality calls.
#' @param target.fdr Target FDR used to find candidates; by default the one
#'   used for calling.
#' @param rescue.target.fdr FDR cutoff applied to `rescue.fdr`.
#' @param muttype `"snv"` or `"indel"`.
#' @return A list: `rescue.target.fdr`, `sig.homogeneity.test` (p-value),
#'   `postp` (per-channel log10 artifact/true ratio), `test.spectrum` (the
#'   candidates' spectrum), `true.sig`, `artifact.sig`, `nmuts` (number of
#'   candidates), `weight.true`, `weight.artifact` and `relative.error` of
#'   the fit. [mutsig_rescue()] stores it in `object@mutsig.rescue[[muttype]]`.
#' @family mutation signatures and signature-based rescue
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' utils::data(snv.artifact.signature.v3, package="scan2")
#' # A flat true signature, for illustration only
#' flat <- as_spectrum(sbs96(levels(sbs96(character(0)))))
#' y <- data.table::copy(x)   # rescue modifies the table by reference
#' r <- mutsig_rescue_one(y, artifact.sig=snv.artifact.signature.v3,
#'     true.sig=flat, muttype="snv")
#' r$nmuts
#' table(y@gatk$rescue)
mutsig_rescue_one <- function(object, artifact.sig, true.sig,
    target.fdr=object@call.mutations$target.fdr,
    rescue.target.fdr=0.01, muttype=c('snv', 'indel'))
{
    mt <- match.arg(muttype)

    if (is(object, 'summary.SCAN2'))
        stop('mutsig rescue on summary objects currently disabled')

    # All work in this function will be done on a copy of the object with a much, much
    # smaller GATK table.  Results will be joined back at the end.
    tmpgatk <- reduce_table(data(object), target.fdr=target.fdr)

    sigtype <- if (mt == 'snv') sbs96 else id83
    mutsigs <- sigtype(tmpgatk[muttype == mt & filter.reasons == 'pre.amplification.artifact']$mutsig)

    sigscores <- get_sig_score(mutsigs=mutsigs,
        artifact.sig=artifact.sig, true.sig=true.sig)

    # it doesn't seem to be possible to use a column assigned by := for another
    # assignment in the same data.table statement.  i.e., to combine all of these
    # into a single statement.
    tmpgatk[muttype == mt & filter.reasons == 'pre.amplification.artifact',
        rweight := as.numeric(10^-sigscores$postp[mutsig])]  # as.numeric: get rid of table class
    tmpgatk[muttype == mt & filter.reasons == 'pre.amplification.artifact', rescue.fdr := 
        lysis.pv / (lysis.pv + lysis.beta * rweight * nt/na)]

    # rescue refers uniquely to rescued sites, even though regularly PASSed sites
    # would also meet these criteria.
    tmpgatk[muttype == mt & filter.reasons == 'pre.amplification.artifact', rescue := 
        !pass & rescue.fdr <= rescue.target.fdr]
    data.table::setkey(tmpgatk, chr, pos, refnt, altnt)  # probably should already be this way

    # Now join the results back to the main (much larger) table.
    # This modifies object by reference, no need to return it.
    #
    # Handle the class situation manually. The class=SCAN2 scenario updates
    # a massive ~2.5-3.0 Gb data.table, which we must be careful not to copy.
    if (is(object, 'SCAN2')) {
        # Apply blank entries to the whole table since only the part joining
        # to `tmpgatk` will be updated below.
        object@gatk[ , c('rescue.candidate', 'rweight', 'rescue.fdr', 'rescue') :=
            list(FALSE, NA_real_, NA_real_, FALSE)]
        object@gatk[tmpgatk, on=.(chr, pos, refnt, altnt),
            c('rescue.candidate', 'rweight', 'rescue.fdr', 'rescue') :=
                list(TRUE, i.rweight, i.rescue.fdr, i.rescue)]
    } else if (is(object, 'summary.SCAN2')) {
        gs <- summarize_gatk(object, quiet=FALSE)
        object@gatk.info <- gs$gatk.info
        object@gatk.calls <- gs$gatk.calls
        object@gatk <- gs$filtered.gatk
        object@gatk.shared <- gs$shared.gatk
    } else {
        stop("`object' must be class=SCAN2 or summary.SCAN2")
    }


    # Compute the signature homogeneity test w.r.t. the true signature provided
    # to this function.
    sig.homogeneity.test <- sig_homogeneity_test(object, true.sig, muttype)

    list(rescue.target.fdr=rescue.target.fdr,
        sig.homogeneity.test=sig.homogeneity.test,
        postp = sigscores$postp,
        test.spectrum=as_spectrum(mutsigs),
        true.sig=true.sig,
        artifact.sig=artifact.sig,
        nmuts=length(mutsigs),
        weight.true=sigscores$weight.true,
        weight.artifact=sigscores$weight.artifact,
        relative.error=sigscores$rel.error)
}


# Produces a weight vector of the same length as the provided signatures
# (which must all be of the same length). High values (>0) indicate high
# likelihood of originating from the artifact signature; low values (<0)
# indicate high likelihood of originating from the true signature.
#
# mutsigs - mutation signature channel values for each mutation under
#    consideration for rescue.  DO NOT call as_spectrum() before calling
#    get_sig_score().

#' Score mutation channels as true or artifact by signature fitting
#'
#' Fits a set of mutations as a non-negative mix of a true mutation
#' signature and an artifact signature, then scores each channel by how much
#' more likely it is to come from the artifact. Used by
#' [mutsig_rescue_one()].
#'
#' The spectrum of `mutsigs` is fit with [pracma::lsqnonneg()]. `eps` is
#' added to both weights so that their ratio always exists; because the
#' spectrum is normalized to sum to 1, the weights are on a comparable scale,
#' but `eps` can matter when a weight is small. The score of channel `c` is
#' `log10(artifact.sig[c] * w.artifact) - log10(true.sig[c] * w.true)`:
#' above 0, the channel is more likely artifact; below 0, more likely true.
#'
#' @param mutsigs Factor of mutation channels, one per mutation, as from
#'   [sbs96()] or [id83()]. Do not convert it with [as_spectrum()] first.
#' @param true.sig,artifact.sig Signatures: probability vectors over the
#'   same channels.
#' @param eps Value added to each fitted weight.
#' @return A list: `postp` (the score of every channel, a named table),
#'   `weight.true` and `weight.artifact` (fitted weights plus `eps`) and
#'   `rel.error` (relative residual of the fit; `NaN` if `mutsigs` is
#'   empty).
#' @family mutation signatures and signature-based rescue
#' @template ai-note
#' @export
#' @examples
#' utils::data(snv.artifact.signature.v3, package="scan2")
#' art <- snv.artifact.signature.v3
#' flat <- as_spectrum(sbs96(levels(sbs96(character(0)))))
#' set.seed(1)
#' muts <- sbs96(sample(names(art), 50, replace=TRUE, prob=art))
#' sc <- get_sig_score(mutsigs=muts, true.sig=flat, artifact.sig=art)
#' sc$weight.artifact
#' head(sort(sc$postp))
get_sig_score <- function(mutsigs, true.sig, artifact.sig, eps=0.001) {
    # pracma::lsqnonneg needs a vector; a 'table' doesn't cut it
    test.spectrum <- as.numeric(as_spectrum(mutsigs))

    sigs <- cbind(true.sig, artifact.sig)
    weights <- pracma::lsqnonneg(sigs, test.spectrum)$x
    rel.error <- norm(test.spectrum - as.vector(sigs %*% weights), type='2') / norm(test.spectrum, type='2')

    # Force weight > 0 so ratios always exist; weights can sometimes
    # be small so adding eps may have a large effect; but this is
    # somewhat controlled by using as_spectrum() on test.spectrum,
    # which converts the spectrum into a probability distn (i.e.,
    # sum(all channels) = 1).
    weights <- weights + eps
    # if we assume there are only 2 possible generating signatures,
    # then dividing weights by sum(weights) would convert the fit
    # weights into probabilities. but there's no numerical need for
    # that since we only ever consider the ratio of the weights.
    # a better future method might consider the remaining error in
    # the fit to encapsulate all other unknown processes.
    postp <- log10(artifact.sig*weights[2]) - log10(true.sig*weights[1])
    list(postp=postp, weight.true=weights[1], weight.artifact=weights[2], rel.error=rel.error)
}


#' Test whether a cell's mutation spectrum fits the true signature
#'
#' Tests whether a cell's mutations could plausibly be a sample from the
#' true mutation signature. A low p-value suggests the cell's spectrum
#' differs from the others', e.g. because of a different mutational process
#' or artifacts. [mutsig_rescue()] runs it on every cell.
#'
#' `sig_homogeneity_test()` counts the cell's high quality calls (see
#' [get_high_quality_mutations()]) per channel and calls
#' `sig_homogeneity_test_vs_sig()`. That is a Monte Carlo exact multinomial
#' test: it draws `n.samples` spectra with the same number of mutations from
#' `true.sig` and returns the fraction that are less probable than the
#' observed one.
#'
#' @param object A [SCAN2][SCAN2-class] object.
#' @param true.sig Signature of true mutations: a probability vector over
#'   the SBS96 or ID83 channels.
#' @param muttype `"snv"` or `"indel"`.
#' @param true.muts Table of mutation counts per channel, in the channel
#'   order of `true.sig` (e.g. `table(sbs96(mutsigs))`).
#' @param n.samples Number of random spectra.
#' @param seed Random seed, for reproducibility.
#' @return The p-value, between 0 and 1. With no mutations it is 0.
#' @family mutation signatures and signature-based rescue
#' @template ai-note
#' @export
#' @examples
#' utils::data(snv.artifact.signature.v3, package="scan2")
#' art <- snv.artifact.signature.v3
#' set.seed(2)
#' obs <- table(sbs96(sample(names(art), 40, replace=TRUE, prob=art)))
#' sig_homogeneity_test_vs_sig(obs, art, n.samples=1000)   # drawn from art: large
#' flat <- as_spectrum(sbs96(levels(sbs96(character(0)))))
#' sig_homogeneity_test_vs_sig(obs, flat, n.samples=1000)  # does not fit: small
sig_homogeneity_test <- function(object, true.sig, muttype=c('snv', 'indel')) {
    muttype <- match.arg(muttype)
    true.muts <- get_high_quality_mutations(data(object), muttype=muttype)
    if (muttype == 'snv')
        true.muts <- table(sbs96(true.muts$mutsig))
    if (muttype == 'indel')
        true.muts <- table(id83(true.muts$mutsig))
    
    sig_homogeneity_test_vs_sig(true.muts, true.sig)
}


#' @rdname sig_homogeneity_test
#' @export
sig_homogeneity_test_vs_sig <- function(true.muts, true.sig, n.samples=1e5, seed=10) {
    withr::local_seed(seed)   # for reproducibility
    logp.cell <- dmultinom(true.muts, size=sum(true.muts), prob=true.sig, log=TRUE)
    randoms <- stats::rmultinom(n.samples, sum(true.muts), prob=true.sig)
    logps <- apply(randoms, 2, dmultinom, size=sum(true.muts), prob=true.sig, log=TRUE)
    mean(logps < logp.cell)
}
