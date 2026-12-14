#######################################################################
# Mutation signature utilities.  While used by plotting, these are far
# more general and belong elsewhere.
#######################################################################

#' Mutation signature channel factors (SBS96 and ID83)
#'
#' `sbs96()` and `id83()` turn mutation signature channel names into an
#' ordered factor with all 96 SNV or 83 indel channels as levels, in the
#' standard COSMIC plotting order. Tabulating such a factor counts every
#' channel, including empty ones. `is_sbs96()` and `is_id83()` test whether
#' a vector of channel names is exactly the full channel list in that order.
#'
#' SBS96 channels are written `NNN:R>A`: the trinucleotide context, then the
#' reference and alternate base of the middle (pyrimidine) base, e.g.
#' `"TCG:C>T"`. ID83 channels are written `size:type:base:repeat`, e.g.
#' `"1:Del:C:0"`, `"2:Ins:R:1"` or `"3:Del:M:2"` (deletion with
#' microhomology), following SigProfiler's ID83 naming.
#' The channel names are the ones stored in the `mutsig` column of SCAN2
#' tables. Names that are not channels become `NA`.
#'
#' Call `sbs96(c())` or `id83(c())` to get an empty factor whose levels are
#' the channel list.
#'
#' @param x For `sbs96()` and `id83()`: a character vector of channel names.
#'   For `is_sbs96()` and `is_id83()`: a character vector to test, usually
#'   the row names of a spectrum matrix.
#' @param colname Unused.
#' @param reference The channel list to compare to; the default is the full
#'   SBS96 or ID83 list.
#' @return `sbs96()` and `id83()`: an ordered factor with 96 or 83 levels.
#'   `is_sbs96()` and `is_id83()`: `TRUE` or `FALSE`; `FALSE` when the length
#'   differs from the channel list.
#' @seealso [as_spectrum()] to count channels; [plot_sbs96()] to plot them.
#' @family mutation signatures and signature-based rescue
#' @template ai-note
#' @export
#' @examples
#' f <- sbs96(c("TCG:C>T", "ACA:C>A", "TCG:C>T"))
#' nlevels(f)
#' head(levels(f))
#' table(f)[c("ACA:C>A", "TCG:C>T")]
#' head(levels(id83(c())))
#' is_sbs96(levels(sbs96(c())))
#' is_id83(levels(sbs96(c())))
sbs96 <- function(x, colname) {
    sbs96.channel.order <- paste0(rep(c("A", "C", "G", "T"), each = 4), rep(c("C", "T"), 
        each = 48), rep(c("A", "C", "G", "T"), times = 4), ":", rep(c("C", "T"), 
        each = 48), ">", c(rep(c("A", "G", "T"), each = 16), 
        rep(c("A", "C", "G"), each = 16)))
    factor(x, levels=sbs96.channel.order, ordered=TRUE)
}

# return TRUE if x is the same set of levels in the same order as sbs96
#' @rdname sbs96
#' @export
is_sbs96 <- function(x, reference=levels(sbs96(c()))) {
    if (length(x) == length(reference)) {
        all(x == reference)
    } else {
        FALSE
    }
}

#' @rdname sbs96
#' @export
id83 <- function(x) {
    id83.channel.order <- paste(
        c(rep(1,24), rep(rep(2:5,each=6),2),c(2,3,3,4,4,4,5,5,5,5,5)),
        c(rep(c('Del', 'Ins'), each=12), rep(c('Del', 'Ins'), each=24), rep('Del', 11)),
        c(rep(rep(c('C','T'), each=6), 2), rep('R',48), rep('M', 11)),
        c(rep(0:5, 12), c(1, 1,2, 1:3, 1:5)),
        sep=':')
    factor(x, levels=id83.channel.order, ordered=TRUE)
}

# return TRUE if x is the same set of levels in the same order as id83
#' @rdname sbs96
#' @export
is_id83 <- function(x, reference=levels(id83(c()))) {
    if (length(x) == length(reference)) {
        all(x == reference)
    } else {
        FALSE
    }
}

# Simple extension of R's base table() function to make normalizing
# mutation spectra more convenient.
# 
# x - a factor()ized vector of mutation signature channels
# eps - a minimum count value to add to all channels in the spectrum.
#       added *BEFORE* conversion to fraction, if fraction=TRUE. eps is
#       ignored if fraction=FALSE.
# fraction - express the mutation spectrum as a probability density
#       function rather than counts; i.e., ensure the spectrum sums to 1.
#' Count mutation signature channels into a spectrum
#'
#' Tabulates a factor of mutation signature channels into a spectrum of
#' counts or fractions. A thin wrapper around [base::table()] that makes
#' normalizing spectra easier.
#'
#' Because `x` is a factor (from [sbs96()] or [id83()]), every channel is
#' reported, including channels with no mutations. With `fraction=TRUE`,
#' `eps` is added to every channel before dividing by the total, so that no
#' channel has probability 0.
#'
#' @param x A factor of channels, from [sbs96()] or [id83()]. A character
#'   vector also works, but then only the channels present are counted.
#' @param eps Count added to every channel before conversion to fractions.
#'   Ignored when `fraction=FALSE`.
#' @param fraction If `TRUE`, return fractions that sum to 1 instead of
#'   counts.
#' @return A [base::table] with one entry per channel. With `fraction=TRUE` and an
#'   empty `x`, the counts (all 0) are returned unchanged, to avoid dividing
#'   by 0.
#' @family mutation signatures and signature-based rescue
#' @template ai-note
#' @export
#' @examples
#' f <- sbs96(c("TCG:C>T", "ACA:C>A", "TCG:C>T"))
#' sp <- as_spectrum(f, fraction=FALSE)
#' sp[sp > 0]
#' sum(as_spectrum(f, eps=0.1))
#' head(as_spectrum(f, eps=0.1))
as_spectrum <- function(x, eps = 0, fraction = TRUE) {
    # Critical: when applied to factors, table() will reports ALL channels,
    # even 0 count channels.
    t <- table(x)  
    if (fraction && length(x) > 0) {  # avoid div by 0 when length=0
        t <- t + eps
        t <- t/sum(t)
    }
    t
}


#######################################################################
# Mutation signature plotting
#######################################################################

sbs96.cols <- rep(c('deepskyblue', 'black', 'firebrick2', 'grey', 'chartreuse3', 'pink2'), each=16)

id83.cols <- col <- rep(c('#FBBD75', '#FC7F24', '#B0DB8E', '#3B9F36',
    '#FBC9B6', '#F8896D', '#EE453A', '#B91C22', '#C5D4E4', '#8DBAD2',
    '#4D98C6', '#1D65A8', '#E1E1EE', '#B5B6D6', '#8684BA', '#614398'),
    c(rep(6,12), 1,2,3,5))

# x - there are several ways to specify mutation signatures for plotting.
#   (1) a vector of characters of the recognized sbs96() levels
#   (2) a vector of sbs96 factors
#   (3) a SCAN2 object - passig sites are used
#   (4) a summary.SCAN2 object - passing sites are used
#   (5) a list of SCAN2 or summary.SCAN2 objects. mixes of the two are not allowed
#       cases (3)-(5) use the default mutsig() function.  other accessors that return
#       the signatures of other subsets of calls can be used through the matrix case
#       (8) below.
#   (6) a spectrum (recognized by class(x)=table)
#   (7) a data.table, from which the "mutsig" column will be used
#   (8) a matrix with rownames=mutsig channel names of a known type, colnames=sample names
#
# show.types - show a legend of N>N mutation types
# show.detailed.types - show trinucleotide contexts on x-axis
#
# We recommend using the 'title' parameter rather than 'main' to title the plot. This
# allows a more compact display that is often desirable when examining many spectra. 
# title - If title=NULL, try to identify a sample name via:
#       a. if 'sample' is in colnames(x)
#       b. x is a SCAN2/summary.SCAN2
#   If found, print the sample name in the top left of the plot.
#   If title is not NULL, print title in the top left of the plot.
#' Plot SBS96 and ID83 mutation spectra
#'
#' Bar plots of SNV (SBS96) or indel (ID83) mutation spectra, one panel per
#' sample, colored by mutation type in the usual COSMIC style. Use them to
#' look at the mutational signature of a cell's calls or of any set of
#' mutations.
#'
#' `x` can be given in several forms:
#' * a character vector of channel names, or a factor from [sbs96()] or
#'   [id83()];
#' * a [SCAN2][SCAN2-class] or [summary.SCAN2][summary.SCAN2-class] object,
#'   or a list of either (not mixed): the passing calls are plotted, via
#'   [mutsig()];
#' * a spectrum ([base::table]), e.g. from [as_spectrum()];
#' * a data.table with a `mutsig` column, such as from [passing()]; if its
#'   `sample` column holds a single sample, that name is the panel title;
#' * a numeric matrix with channel names as row names and samples as
#'   columns, e.g. from [mutsig()]. Use this form to plot other subsets of
#'   calls.
#'
#' Several samples are laid out with [layout()] in columns of at most
#' `max.nrow` panels.
#'
#' `prehelper_plot_mutsig()` converts any of these forms into a spectrum
#' matrix and detects whether it is SBS96 or ID83. `helper_plot_mutsig()`
#' lays out and plots a spectrum matrix, and `helper_plot_mutsig_one()`
#' draws one panel. They are the building blocks of the two plot functions.
#'
#' A panel title is needed: with `title=NULL` the sample name is used, and
#' if none is found (character, factor or table input) the plot stops with
#' an error. Give `title` in that case.
#'
#' @param x Mutations to plot; see Details.
#' @param eps Count added to every channel before conversion to fractions.
#'   Ignored when `fraction=FALSE`.
#' @param fraction If `TRUE`, plot fractions that sum to 1 instead of counts.
#' @param show.types If `TRUE`, label the mutation types (C>A, ...; or del
#'   C, ins 2, ...) above the bars.
#' @param show.detailed.types If `TRUE`, label every channel on the x axis
#'   (the trinucleotide context for SBS96, the full channel name for ID83).
#' @param title Text shown in the top left of every panel. `NULL` uses the
#'   sample name.
#' @param title.cex Text size of the title.
#' @param max.nrow Maximum number of panels per column when plotting several
#'   samples.
#' @param uniform.y.axis If `TRUE`, all panels share one y axis; otherwise
#'   each panel is scaled to its own maximum.
#' @param ... Further arguments passed to [graphics::barplot()].
#' @return Called to draw a plot; the return value is not meaningful.
#'   `prehelper_plot_mutsig()` returns a list with `mode` (`"sbs96"` or
#'   `"id83"`) and `spectrum`, a matrix with one row per channel and one
#'   column per sample.
#' @seealso [plot_mutsig_rescue()] for an overview of signature-based rescue.
#' @family plotting
#' @template ai-note
#' @export
#' @examples
#' s <- example_scan2(summary=TRUE)
#' plot_sbs96(s, show.types=TRUE)
#' plot_id83(s)
#'
#' # Any set of channel names; a title is required here
#' plot_sbs96(c("TCG:C>T", "ACA:C>A", "TCG:C>T"), title="Three SNVs")
#'
#' # One panel per sample from a matrix
#' plot_sbs96(mutsig(list(s, s), sigtype="sbs96"))
plot_sbs96 <- function(x, eps=0, fraction=FALSE, show.types=FALSE, show.detailed.types=FALSE, title=NULL, title.cex=1, max.nrow=8, uniform.y.axis=TRUE, ...)
{
    mutsig.data <- prehelper_plot_mutsig(x=x, eps=eps, fraction=fraction, factor.fn=sbs96)

    helper_plot_mutsig(spectrum=mutsig.data$spectrum, mode=mutsig.data$mode,
        colors=sbs96.cols, axis.cex=0.7, max.nrow=max.nrow, title=title, title.cex=title.cex,
        uniform.y.axis=uniform.y.axis,
        show.types=show.types, show.detailed.types=show.detailed.types, ...)
}

#' @rdname plot_sbs96
#' @export
plot_id83 <- function(x, eps=0, fraction=FALSE, show.types=FALSE, show.detailed.types=FALSE, title=NULL, title.cex=1, max.nrow=8, uniform.y.axis=TRUE, ...)
{
    mutsig.data <- prehelper_plot_mutsig(x=x, eps=eps, fraction=fraction, factor.fn=id83)

    helper_plot_mutsig(spectrum=mutsig.data$spectrum, mode=mutsig.data$mode,
        colors=id83.cols, axis.cex=0.7, max.nrow=max.nrow, title=title, title.cex=title.cex,
        uniform.y.axis=uniform.y.axis,
        show.types=show.types, show.detailed.types=show.detailed.types, ...)
}

# Handle all of the possible forms of x
#' @rdname plot_sbs96
#' @param factor.fn [sbs96()] or [id83()]: the channel type expected when
#'   `x` is not a matrix.
#' @export
prehelper_plot_mutsig <- function(x, factor.fn, eps=0, fraction=FALSE) {
    if (is.numeric(x) && length(dim(x)) == 2) {
        # x is a numeric matrix. see if the rownames match a known mutation signature type.
        # if it does, then it is already in the proper format. sample names as colum names
        # are a bonus.
        if (is_sbs96(rownames(x))) {
            mode <- 'sbs96'
        } else if (is_id83(rownames(x))) {
            mode <- 'id83'
        } else {
            stop('x is a matrix, but its rownames do not match a known mutation signature type')
        }
        spectrum <- x
        if (fraction)
            spectrum <- apply(spectrum, 2, function(col) (col + eps) / sum(col + eps))
    } else {
        sample.name <- NULL
        if (is_sbs96(levels(factor.fn(c())))) {
            mode <- 'sbs96'
        } else if (is_id83(levels(factor.fn(c())))) {
            mode <- 'id83'
        } else {
            stop('factor.fn() does not match sbs96 or id83')
        }

        if (is(x, 'SCAN2') || is(x, 'summary.SCAN2') || is(x, 'list')) {
            spectrum <- mutsig(x, sigtype=mode, eps=eps, fraction=fraction)
        } else {
            if (is.data.table(x)) {
                spectrum <- as_spectrum(factor.fn(x$mutsig), eps=eps, fraction=fraction)
                if ('sample' %in% colnames(x) && all(x$sample == x$sample[1]))
                    sample.name <- x$sample[1]
            } else if (is.character(x)) {
                spectrum <- as_spectrum(factor.fn(x), eps=eps, fraction=fraction)
            } else if (is.factor(x)) {
                if (!all(levels(x) == levels(factor.fn(c()))))
                    stop("x is factor but levels do not match factor.fn(c())")
                spectrum <- as_spectrum(x, eps=eps, fraction=fraction)
            } else if (is(x, 'table')) {
                # nothing to do
                spectrum <- x
            } else {
                stop("x must be character, factor, table, data.table or a SCAN2 object")
            }
            spectrum <- t(t(spectrum))
            colnames(spectrum) <- sample.name
            names(dimnames(spectrum)) <- NULL
        }
    }

    list(mode=mode, spectrum=spectrum)
}

#' @rdname plot_sbs96
#' @param spectrum For `helper_plot_mutsig()`: a spectrum matrix, one row
#'   per channel and one column per sample. For `helper_plot_mutsig_one()`:
#'   one sample's spectrum as a named vector.
#' @param colors Bar colors, one per channel.
#' @param ylim y-axis limits. By default from 0 to 1.2 times the largest
#'   value, leaving room for the title.
#' @param mode `"sbs96"` or `"id83"`.
#' @param axis.cex Text size of the channel labels.
#' @export
helper_plot_mutsig <- function(spectrum, colors, ylim, mode=c('sbs96', 'id83'), axis.cex=0.7, show.types=FALSE, show.detailed.types=FALSE, max.nrow=8, title=NULL, title.cex=1, uniform.y.axis=TRUE, ...)
{
    mode <- match.arg(mode)

    botlines <- 1/4
    if (show.detailed.types && mode == 'id83')
        botlines <- botlines + 5*axis.cex   # format: N:NNN:N:N 
    else if (show.detailed.types && mode == 'sbs96')
        botlines <- botlines + 2*axis.cex     # format: NNN

    toplines <- 1/2
    if (show.types)
        toplines <- toplines + 1

    if (ncol(spectrum) > 1) {
        lm <- matrix(0, nrow=min(max.nrow, ncol(spectrum)), ncol=ceiling(ncol(spectrum)/max.nrow))
        lm[seq_len(ncol(spectrum))] <- seq_len(ncol(spectrum))
        layout(lm)
    }

    if (missing(ylim))
        ylim <- c(0, max(spectrum)*1.20)

    mar <- c(botlines,4,toplines,1/4)
    for (i in seq_len(ncol(spectrum))) {
        # only use this column's max count to determine y-axis. still add extra space
        # for title.
        if (!uniform.y.axis)
            ylim <- c(0, 1.2*max(spectrum[,i]))
        sample.name <- colnames(spectrum)[i]   # colnames(spectrum) are lost due to [,i]
        helper_plot_mutsig_one(spectrum=spectrum[,i], mode=mode,
            colors=colors, ylim=ylim, mar=mar,
            title=ifelse(is.null(title), sample.name, title), title.cex=title.cex,
            show.types=show.types, show.detailed.types=show.detailed.types, ...)
    }
}

#' @rdname plot_sbs96
#' @param mar Plot margins, as in [graphics::par()].
#' @export
helper_plot_mutsig_one <- function(spectrum, colors, ylim, mar, title=NULL, title.cex=1, mode=c('sbs96', 'id83'), axis.cex=0.7, show.types=FALSE, show.detailed.types=FALSE, ...)
{
    mode <- match.arg(mode)
    oldpar <- par(mar=mar)
    p <- barplot(spectrum, col=colors, space=0.5,
        xaxs='i', border=NA, xaxt='n', ylim=ylim, ...)

    if (show.detailed.types) {
        x.names <- names(spectrum)
        # sbs96 names are NNN:N>N where NNN is the trinucleotide context and
        # N>N is the base change.  get rid of the base change portion.
        if (mode == 'sbs96')
            x.names <- sub(pattern=':.>.', replacement='', x=x.names)

        line <- ifelse(mode == 'sbs96', -1, -1)
        axis(side=1, at=p, labels=x.names, tick=FALSE,
            family='mono', las=3, cex.axis=axis.cex, line=line)
    }

    if (mode == 'sbs96') {
        abline(v=(p[seq(4,length(p)-1,4)] + p[seq(5,length(p),4)])/2,
            col=c(rep('grey', 3), 'black'))
        if (show.types) {
            # mutation types are [context]:[refbase]>[altbase]
            #legend('topright', ncol=2, legend=c('C>A','C>G','C>T','T>A','T>C','T>G'),
                #fill=sbs96.cols[seq(1, length(sbs96.cols), 16)])
            mtext(text=c('C>A', 'C>G', 'C>T', 'T>A', 'T>C', 'T>G'),
                side=3, font=2,  # font=2 -> bold font
                at=c(mean(p[1:16]), mean(p[17:32]), mean(p[33:48]),
                    mean(p[49:64]), mean(p[65:80]), mean(p[81:96])))
        }
    } else if (mode == 'id83') {
        abline(v = (p[seq(6, length(p) - 11, 6)] + p[seq(7, length(p)-10,6)])/2, col="grey")
        if (show.types) {
            mtext(text=c('del C', 'del T', 'ins C', 'ins T', 'del 2', 'del 3', 'del 4',
                'del 5+', 'ins 2', 'ins 3', 'ins 4', 'ins 5+', 'microhom.'),
                side=3, at=c(mean(p[1:6]), mean(p[7:12]), mean(p[13:18]),
                    mean(p[19:24]), mean(p[25:30]), mean(p[31:36]),
                    mean(p[37:42]), mean(p[43:48]), mean(p[49:54]),
                    mean(p[55:60]), mean(p[61:66]), mean(p[67:72]), mean(p[73:83])))
        }
    }

    if (!is.null(title) && nchar(title) > 0) {
        legend('topleft', legend=title, box.col=NA, bg='white',
            inset=c(0.01, 0), x.intersp=0, text.font=2, cex=title.cex)
    }

    par(oldpar)
}




#######################################################################
# Plots for AB model and SCAN-SNV internal estimation procedures
#######################################################################

# Plot AB model and error distributions for a single site
#' Legacy SCAN-SNV diagnostic plots
#'
#' Plots kept from SCAN-SNV, the predecessor of SCAN2, for the allele
#' balance (AB) model at one site and for the FDR control heuristic.
#' `plot_ab()` plots the mutation and error models at one site against
#' depth, and the false positive rate (alpha) versus power (beta) curve.
#' `plot_fcontrol()` compares the VAF distributions of germline and somatic
#' candidate sites, then shows the estimated true and artifact counts per
#' VAF bin for each assumed number of true mutations. `plot_fdr()` shows,
#' for several depths, the FDR, alpha and power reached at each VAF bin
#' when the target FDR is applied.
#'
#' These are not used by the SCAN2 pipeline. `plot_ab()` expects a
#' SCAN-SNV per-site object that SCAN2 no longer creates. `plot_fdr()`
#' calls `match.fdr()`, which no longer exists, so it currently fails.
#'
#' @param ab A list with `td` (a data frame with columns `dp`, `mut`,
#'   `err1` and `err2`), `alphas` and `betas`, as made by SCAN-SNV.
#' @param fc The result of [fcontrol()]: a list with `binmids`, `g`
#'   (germline VAF counts), `s` (somatic candidate VAF counts) and `pops`
#'   (one matrix of true and artifact counts per bin for each assumed
#'   population).
#' @param dps Depths at which to compute the FDR curves.
#' @param target.fdr Target FDR.
#' @param div Passed to `match.fdr()`.
#' @return Called to draw a plot; the return value is not meaningful.
#' @family plotting
#' @template ai-note
#' @keywords internal
#' @export
#' @examples
#' s <- example_scan2(summary=TRUE)
#' d <- data(s)
#' fc <- fcontrol(germ.df=d[training.site == TRUE & muttype == "snv"],
#'     som.df=d[somatic.candidate == TRUE & muttype == "snv"], bins=10)
#' plot_fcontrol(fc)
#' \dontrun{
#' # Needs a SCAN-SNV per-site AB object
#' plot_ab(ab)
#' # Fails: match.fdr() is not defined in scan2
#' plot_fdr(fc)
#' }
plot_ab <- function(ab) {
    layout(matrix(1:4,nrow=2,byrow=TRUE))
    td <- ab$td[order(ab$td$dp),]
    plot(td$dp, td$mut, type='l', ylim=range(td[,c('mut', 'err1', 'err2')]),
        xlab="Depth", ylab="Model probabiblity")
    lines(td$dp, td$err, lty='dotted', col=2)
    plot(ab$alphas, ab$betas, xlab='FP rate', ylab='Power')
    abline(h=0, lty='dotted')
    plot(ab$alphas, ab$betas, log='x', xlab='log(FP rate)', ylab='Power')
    abline(h=0, lty='dotted')
}

# Plot histograms of the numbers of estimated TPs and FPs in
# a particular subset of SNV candidates (typically stratified
# by VAF and DP).
#' @rdname plot_ab
#' @export
plot_fcontrol <- function(fc) {
    layout(matrix(1:(1+length(fc$pops)), nrow=1))
    plot(fc$binmids, fc$g/sum(fc$g),
        ylim=range(c(fc$g/sum(fc$g), fc$s/sum(fc$s))),
        type='l', lwd=2)
    lines(fc$binmids, fc$s/sum(fc$s), col=2, lwd=2)

    for (i in seq_along(fc$pops)) {
        pop <- fc$pops[[i]]
        barplot(names.arg=fc$binmids, t(pop), col=1:2,
            main=sprintf('Assumption: ~%d true sSNVs', sum(round(pop[,1],0))), las=2)
        legend('topright', fill=1:2, legend=c('Ntrue', 'Nartifact'))
    }
}

# using the (alpha, beta) relationships and fcontrol population
# estimations, determine average sensitivity per AF with a
# (theoretically) controlled FDR
#' @rdname plot_ab
#' @export
plot_fdr <- function(fc, dps=c(10,20,30,60,100,200), target.fdr=0.1, div=2) {
    afs <- fc$binmids
    layout(matrix(1:(3*length(fc$pops)), nrow=3))
    for (i in seq_along(fc$pops)) {
        # from fcontrol: pops[[i]] has rows corresponding to afs
        pop <- fc$pops[[i]]
        l <- lapply(dps, function(dp) {
            sapply(seq_along(afs), function(i)
                match.fdr(afs[i], dp, nt=pop[i,1], na=pop[i,2],
                    target.fdr=target.fdr, div=div)
            )
        })
        matplot(x=afs, sapply(l, function(ll) ll[3,]), type='l', lty=1,
            main=sprintf("Assuming %d true sSNVs", sum(pop[,1])),
            xlab="AF (binned)", ylab="FDR", ylim=c(0, 1.1*target.fdr))
        abline(h=target.fdr, lty='dotted')
        matplot(x=afs, sapply(l, function(ll) ll[1,]), type='l', lty=1,
            xlab="AF (binned)", ylab="log(alpha)", log='y', ylim=c(1e-5,1))
        abline(h=10^-(1:5), lty=2)
        matplot(x=afs, sapply(l, function(ll) ll[2,]), type='l', lty=1,
            xlab="AF (binned)", ylab="Power", ylim=0:1)
    }
}


###############################################################################
# Plot the AB model (w/confidence bands), nearby training hSNPs and candidate
# sites against genomic position.
#
# summary objects only keep a small amount of training hSNPs and candidates
# around each mutation, so the size of the region that can be shown is smaller.
#
# NOTE: `site` plots the `site`th row in the raw data table, whether that is
# a candidate somatic mutation, germline variant, or not even a valid candidate
# in this cell. Since the raw data table rows differ, `site` corresponds to
# different locations in full SCAN2 objects and summary objects!
###############################################################################

#' Plot the allele balance model around a site
#'
#' Plots, along a stretch of genome around one site, the allele balance
#' (AB) estimated by the Gaussian process model with its confidence band,
#' the germline training sites it was fit on, sequencing depth and the
#' site itself. Use it to check by eye whether a candidate mutation's VAF
#' fits the local allele balance.
#'
#' Choose the site either by `site`, a row number of the object's raw GATK
#' table, or by `chrom` and `position`. Row numbers differ between a full
#' [SCAN2][SCAN2-class] object and its [summary.SCAN2][summary.SCAN2-class],
#' so the same `site` is a different locus in each. The chosen site's row is
#' printed.
#'
#' The plot shows:
#' * the AB estimate (black line) and a band of 2 standard deviations (grey),
#'   drawn by [plot_gp_confidence()];
#' * training germline sites at their phased haplotype-1 fraction: filled
#'   for SNVs (used to fit the AB model), open for indels;
#' * sequencing depth as vertical lines in the bottom fifth of the plot, with
#'   the maximum depth printed and a dotted line at depth 30;
#' * the lysis (pre-amplification) artifact model, one red line per
#'   haplotype, at AB/2 and (1-AB)/2;
#' * the target site's VAF as a green cross, and with
#'   `show.all.candidates=TRUE` all other somatic candidates in red.
#'
#' Somatic candidates are shown by VAF and training sites by AB. AB and VAF
#' differ because genotyping assigns a mutation to the haplotype whose AB is
#' closest to its VAF.
#'
#' With `recompute=TRUE` the AB model is evaluated again at `n.gp.points`
#' evenly spaced points plus every plotted site, using the training SNVs
#' within `gp.extend` bp (at most 150), giving smooth curves. This needs the
#' object's AB model fits and some CPU time. With `recompute=FALSE` the AB
#' stored at each site is used instead; each site is flipped on its own to
#' match its VAF, so the curve can look jagged.
#'
#' The `summary.SCAN2` method uses 10 kb flanks by default, because a summary
#' keeps only sites near each candidate. `helper_plot_region()` does the
#' work on a GATK table and AB fits.
#'
#' @param object A [SCAN2][SCAN2-class] or
#'   [summary.SCAN2][summary.SCAN2-class] object.
#' @param site Row number of the site in the object's raw GATK table. Give
#'   either `site` or both `chrom` and `position`.
#' @param chrom Chromosome of the site.
#' @param position Position of the site.
#' @param upstream,downstream Width of the window shown on each side of the
#'   site, in bp. Sites are selected within `upstream` bp on both sides;
#'   `downstream` only sets where the recomputed curve ends.
#' @param gp.extend Flank, in bp, of training sites used when recomputing
#'   the AB model.
#' @param n.gp.points Number of points at which to recompute the AB model.
#' @param recompute If `TRUE`, recompute the AB model across the window; see
#'   Details.
#' @param show.all.candidates If `TRUE`, also plot the VAFs of the other
#'   somatic candidates in the window.
#' @return Called to draw a plot; the return value is not meaningful.
#' @family plotting
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' plot_region(x, site=1)
#' plot_region(x, chrom="22", position=30008461, upstream=2e4, downstream=2e4)
#'
#' s <- example_scan2(summary=TRUE)
#' plot_region(s, site=1, recompute=FALSE)
setGeneric("plot_region", function(object, site=NA, chrom=NA, position=NA, upstream=5e4, downstream=5e4, gp.extend=1e5, n.gp.points=100, recompute=TRUE, show.all.candidates=FALSE)
    standardGeneric("plot_region"))
#' @rdname plot_region
setMethod("plot_region", "SCAN2", function(object, site=NA, chrom=NA, position=NA,
    upstream=5e4, downstream=5e4, gp.extend=1e5, n.gp.points=100, recompute=TRUE, show.all.candidates=FALSE)
{
    check_slots(object, c('gatk', 'ab.estimates'))
    if (recompute)
        check_slots(object, 'ab.fits')
    gatk <- object@gatk
    ab.fits <- ab_fits(object)
    helper_plot_region(gatk=gatk, ab.fits=ab.fits, site=site, chrom=chrom, position=position,
        upstream=upstream, downstream=downstream, gp.extend=gp.extend, n.gp.points=n.gp.points,
        recompute=recompute, show.all.candidates=show.all.candidates)
})


# for summary.SCAN2, the up/downstream size is smaller to match the filtered gatk table
#' @rdname plot_region
setMethod("plot_region", "summary.SCAN2", function(object, site=NA, chrom=NA, position=NA,
    upstream=1e4, downstream=1e4, gp.extend=1e5, n.gp.points=100, recompute=TRUE, show.all.candidates=FALSE)
{
    check_slots(object, c('gatk'))
    if (recompute)
        check_slots(object, 'ab.fits')
    gatk <- decompress_dt(object@gatk)
    ab.fits <- ab_fits(object)
    helper_plot_region(gatk=gatk, ab.fits=ab.fits, site=site, chrom=chrom, position=position,
        upstream=upstream, downstream=downstream, gp.extend=gp.extend, n.gp.points=n.gp.points,
        recompute=recompute, show.all.candidates=show.all.candidates)
})


# IMPORTANT:
# There is no single, correct way to view the AB estimates and VAFs
# of all sites. This is because genotyping assigns the mutation (or
# germline het, in L-O-O mode) to the haplotype with the closest AB.
#
# That is, AB and VAF are not always the same: VAF always measures
# the fraction of reads supporting the alternate allele while AB
# can refer to the fraction of reads from either haplotype, so long
# as it consistently refers to the same haplotype (by, e.g., phasing).
#
# As an example, suppose nearby het SNPs have VAFs of 0.3 and a
# candidate mutation has VAF=0.7. Such a candidate has exactly the
# expected VAF for a mutation on the opposite allele of the 0.3 hSNPs,
# so the AB for the candidate mutation is set to 1-0.3 for
# computing the various models.  
#
# The best way to display this seems to be:
#   * somatic candidates are always displayed by VAF
#   * training sites are displayed by AB
# 
# When recompute=FALSE:
#   All sites (training, candidate or not) are flipped indepedently (if
#   necessary) to best match the local AB.  This can produce plots with
#   very unsmooth AB patterns.
#' @rdname plot_region
#' @param gatk A SCAN2 GATK table (data.table), as in the `gatk` slot.
#' @param ab.fits AB model parameters, one row per chromosome, as from
#'   [ab_fits()].
#' @export
helper_plot_region <- function(gatk, ab.fits, site=NA, chrom=NA, position=NA,
    upstream=5e4, downstream=5e4, gp.extend=1e5, n.gp.points=250, recompute=TRUE, show.all.candidates=FALSE)
{

    if (!is.na(site) && (!is.na(chrom) || !is.na(position)))
        stop("either site or (chrom,pos) must be specified, but not both")
    if ((!is.na(chrom) && is.na(position)) || (is.na(chrom) && !is.na(position)))
        stop("both chrom and pos must be specified")

    if (!is.na(site)) {
        chrom <- gatk[site,]$chr
        position <- gatk[site,]$pos
        cat('using site', site, '\n')
        print(gatk[site,])
    } else {
        site <- which(gatk[,chr == chrom & pos == position])
    }

    # Sites at which AB was estimated in the genotyper.
    # Each site in 'd' will be plotted with a point.
    # Don't keep sites with no reads in this sample, unless it's a training
    # site. The majority of these 0 read, non-germline sites are here
    # because they had reads in a different sample.
    d <- gatk[chr == chrom &
        pos >= position - upstream & pos <= position + upstream &
        (training.site | somatic.candidate)] # & bulk.gt != '1/1']

    # Recompute does a better job of showing the model, but it does
    # cost some CPU.
    if (recompute) {
        cat("estimating AB in region with", gp.extend, " basepair flanks..\n")
        # ensure that we estimate at exactly pos and at all sites in 'd'
        # other loci are not sites reported in the GATK table, they are
        # only there to make smooth lines.
        est.at <- c(seq(position - upstream, position-1, length.out=n.gp.points/2), position,
                    seq(position+1, position + downstream, length.out=n.gp.points/2),
                    d$position)
        est.at <- sort(unique(est.at))
        fit.chr <- ab.fits[chrom,,drop=FALSE]
        newdt <- gatk[training.site == TRUE & muttype == 'snv' & chr == chrom]
        # infer_gp requires hsnps to have hap1 and hap2 columns
        newdt[, c('hap1', 'hap2') := list(phased.hap1, phased.hap2)]
        gp <- infer_gp1(ssnvs=data.frame(chr=chrom, pos=est.at),
            fit=fit.chr, hsnps=newdt, flank=gp.extend, max.hsnps=150)

        # sign is + if gp.mu in the table has the same sign as the "matched" gp.mu
        # sign is - if match_ab() decided to flip gp.mu
        sign <- sign(match_ab(af=gatk[site,af], gp.mu=gatk[site,gp.mu]) * gatk[site,gp.mu])
        gp[,'gp.mu'] <- sign * gp[,'gp.mu']
        if (sign == -1) {
            # reflect all training sites *except* the target site
            d[training.site==TRUE & chr==chrom & pos != position, c('af', 'phased.hap1', 'phased.hap2') :=
                list(1-af, phased.hap2, phased.hap1)]
        }

        gp <- data.frame(chr=chrom, pos=est.at, ab=1/(1+exp(-gp[,'gp.mu'])), gp)
    } else {
        # Rely on precomputed GP mu/sd (relevant for ALLSITES mode)
        gp <- d
        # Flip the allele balance to match VAF, as is done when computing
        # the AB true and artifact models.
        gp$gp.mu <- match_ab(af=gp$af, gp.mu=gp$gp.mu)
    }

    title <- ifelse(gatk[site,]$somatic.candidate == TRUE, 'Somatic candidate',
        ifelse(gatk[site,]$training.site == TRUE, paste0('Training site (', ifelse(gatk[site,]$muttype == 'snv', '', 'not '), 'used in AB model)'),
            'Unused'))
    title <- paste0(title, ': ', gatk[site,]$muttype, ' ', site)
    plot_gp_confidence(df=gp, add=FALSE,
        xlab=paste('Chrom', d$chr[1], 'position'),
        ylab='Allele fraction',
        main=title, xaxs='i')
    points(d[training.site==TRUE]$pos,
        d[training.site==TRUE, phased.hap1/(phased.hap1+phased.hap2)],
        pch=ifelse(d[training.site==TRUE]$muttype == 'snv', 20, 1),
        cex=1, col=1, ylim=c(-0.2,1))

    # 5*max : restrict the depth to the bottom 20% of plot
    lines(d$pos, d$dp/(5*max(d$dp)), type='h', lwd=2)
    text(d$pos[which.max(d$dp)], 1/5, max(d$dp))
    abline(h=30/(5*max(d$dp)), lty='dotted', col='grey')

    lines(gp$pos, gp$ab/2, lwd=2, col=2)
    lines(gp$pos, (1-gp$ab)/2, lwd=2, col=2)

    # If a site was given, emphasize it
    if (!missing(site)) {
        abline(v=position, lty='dotted')
        # sites that are neither training nor candidate somatics are not in `d`
        if (nrow(d[pos == position]) > 0) {
            # AF doesn't exist if this is a 0 depth site
            if (d[pos == position]$dp > 0) {
                abline(h=d[pos==position]$af, lty='dotted')
                points(position, d[pos == position]$af, pch=4, cex=1.5, lwd=2, col=3)
            }
        }
    }

    if (show.all.candidates) {
        legend('topright', legend=c('Training hSNP', 'Germline hIndel', 'Candidate', 'Target site'),
            pch=c(20,1,20,4), col=c(1, 1:3), pt.cex=c(1, 1,1.5,1.5), bty='n')
        # plot everything except the requested site
        points(d[pos != position & somatic.candidate == TRUE, .(pos, af)], pch=20, col=2, cex=1.5)
    } else { 
        legend('topright', legend=c('Training hSNP', 'Germline hIndel', 'Target site'),
            pch=c(20,1,4), col=c(1,1,3), pt.cex=c(1,1,1.5))
    }
}

# Add 95% confidence bands for AB model to plot.
# NOTE: the 95% probability interval is in the NORMAL space, not the
# fraction space [0,1]. After the logistic transform, the region in
# fraction space may not be an HDR.
#' Draw an allele balance estimate with a confidence band
#'
#' Draws the allele balance (AB) estimated by the Gaussian process model as
#' a line along genomic position, with a shaded band of `sd.mult` standard
#' deviations on each side. [plot_region()] uses it; you can also add it to
#' your own plots.
#'
#' The AB model works in the normal (logit) space: `gp.mu` and `gp.sd` are
#' the mean and standard deviation there. The band is computed in that
#' space and, unless `logspace=TRUE`, mapped to allele fractions in \[0,1\]
#' with the logistic function. After this transform the band is still a 95%
#' probability interval (for `sd.mult=2`), but not necessarily the
#' narrowest one.
#'
#' @param pos Genomic positions.
#' @param gp.mu AB model mean at each position, in logit space.
#' @param gp.sd AB model standard deviation at each position.
#' @param df Optional data frame with columns `pos`, `gp.mu` and `gp.sd`;
#'   if given, it replaces the three arguments above.
#' @param sd.mult Half-width of the band, in standard deviations.
#' @param logspace If `TRUE`, plot in logit space instead of allele fraction.
#' @param tube.col Fill color of the band.
#' @param line.col Color of the AB line and the band's border.
#' @param tube.lty,line.lty Line types of the band border and the AB line.
#' @param add If `TRUE`, draw on the current plot; if `FALSE`, start a new
#'   plot with the y axis from 0 to 1.
#' @param ... Passed to [graphics::plot()] when `add=FALSE`.
#' @return Called to draw a plot; the return value is not meaningful.
#' @family plotting
#' @template ai-note
#' @export
#' @examples
#' pos <- seq(1, 1e5, length.out=50)
#' plot_gp_confidence(pos=pos, gp.mu=sin(pos/2e4), gp.sd=rep(0.4, 50),
#'     add=FALSE, xlab="Position", ylab="Allele balance")
plot_gp_confidence <- function(pos, gp.mu, gp.sd, df, sd.mult=2,
    logspace=FALSE, tube.col=rgb(0.9, 0.9, 0.9),
    line.col='black', tube.lty='solid', line.lty='solid', add=TRUE, ...)
{
    if (!missing(df)) {
        pos <- df$pos
        gp.mu <- df$gp.mu
        gp.sd <- df$gp.sd
    }

    # maybe the analytical solution exists, but why derive it
    if (!logspace) {
        cat("transforming to AF space...\n")
        sd.upper <- 1 / (1 + exp(-(gp.mu + sd.mult*gp.sd)))
        sd.lower <- 1 / (1 + exp(-(gp.mu - sd.mult*gp.sd)))
        gp.mu <- 1 / (1 + exp(-gp.mu))
    } else {
        sd.upper <- gp.mu + sd.mult*gp.sd
        sd.lower <- gp.mu - sd.mult*gp.sd
    }

    if (!add) {
        plot(NA, NA, xlim=range(pos), ylim=0:1, ...)
    }

    polygon(c(pos, rev(pos)), c(gp.mu, rev(sd.lower)),
        col=tube.col, border=line.col, lty=tube.lty)
    polygon(c(pos, rev(pos)), c(gp.mu, rev(sd.upper)),
        col=tube.col, border=line.col, lty=tube.lty)
    lines(pos, gp.mu, lwd=2, col=line.col, lty=line.lty)
}


###############################################################################
# Plot covariance (of allelic imbalance) as a function of the distance between
# two sites.
###############################################################################

#' Plot allele balance correlation against distance
#'
#' Plots how strongly the VAFs of two germline heterozygous SNPs (hSNPs) are
#' correlated as a function of the distance between them. This is the
#' covariance that the allele balance model uses, and the plot checks how
#' well the fitted model matches the data.
#'
#' For one object, three curves are drawn (see [abmodel_cov()]): the
#' approximation from neighboring hSNPs, the same corrected, and the fitted
#' model averaged over chromosomes (red). Dotted vertical lines mark 150 and
#' 300 bp. For a list of objects, only the fitted curve of each object is
#' drawn, to avoid clutter. A full [SCAN2][SCAN2-class] object computes the
#' neighbor correlations on the fly, which takes several seconds; a summary
#' stores them.
#'
#' `helper_plot_abmodel_cov()` plots a matrix from `abmodel_cov(type="all")`.
#'
#' @param x A [SCAN2][SCAN2-class] or [summary.SCAN2][summary.SCAN2-class]
#'   object, or a non-empty list whose elements are all `SCAN2` or all
#'   `summary.SCAN2` objects.
#' @param approx A matrix with columns `dist`, `neighbor`,
#'   `neighbor.corrected` and `fit`, from `abmodel_cov(x, type="all")`.
#' @param ... Passed to [graphics::plot()] or, for a list, to
#'   [graphics::matplot()].
#' @return Called to draw a plot; the return value is not meaningful.
#' @family plotting
#' @template ai-note
#' @export
#' @examples
#' s <- example_scan2(summary=TRUE)
#' plot_abmodel_cov(s)
#' plot_abmodel_cov(list(s, s))
setGeneric("plot_abmodel_cov", function(x, ...) standardGeneric("plot_abmodel_cov"))
#' @rdname plot_abmodel_cov
setMethod("plot_abmodel_cov", "SCAN2", function(x, ...) {
    helper_plot_abmodel_cov(abmodel_cov(x, type='all'), ...)
})

#' @rdname plot_abmodel_cov
setMethod("plot_abmodel_cov", "summary.SCAN2", function(x, ...) {
    helper_plot_abmodel_cov(abmodel_cov(x, type='all'), ...)
})

#' @rdname plot_abmodel_cov
setMethod("plot_abmodel_cov", "list", function(x, ...) {
    check_scan2_list(x)

    # Only allow fit plotting since other lines would be too crowded
    m <- abmodel_cov(x, type='fit')
    matplot(m[,1], m[,-1],
        log='x', type='l', lwd=2, lty='solid', ylim=0:1,
        xlab='Distance between hSNPs (log10)', ylab='Correlation between hSNP VAFs', ...)
})

#' @rdname plot_abmodel_cov
#' @export
helper_plot_abmodel_cov <- function(approx, ...) {
    plot(approx[,c('dist', 'neighbor.corrected')],
        log='x', type='b', pch=16, ylim=0:1,
        xlab='Distance between hSNPs (log10)', ylab='Correlation between hSNP VAFs', ...)
    lines(approx[,c('dist', 'neighbor')], type='b', pch=1, lty='dotted')
    lines(approx[,c('dist', 'fit')], col=2, lwd=2)
    legend('topright', pch=c(16,1,NA), lwd=c(1,1,2), col=c(1,1,2), lty=c('solid','dotted','solid'),
        legend=c('Neighbor hSNP approx (corrected)', 'Neighbor hSNP approx', 'MLE fit (avg. over chroms)'))
    abline(v=c(150,300), lty='dotted')
}



###############################################################################
# Plot a 2D histogram of single cell sequencing depth vs. bulk sequencing depth
###############################################################################

#' Plot single cell depth against bulk depth
#'
#' Draws a 2D histogram of the number of genomic positions at each
#' combination of single cell depth (x axis) and matched bulk depth (y
#' axis). Use it to see the depth distribution of the cell, how uneven its
#' amplification is, and how it compares to the bulk.
#'
#' The autosomes are drawn in one panel and, if the object has them, each
#' sex chromosome in another panel with the same axes. Colors use the
#' viridis scale. By default positions with depth 0 in either sample are
#' left out, because they usually swamp the rest of the plot. Each axis is
#' cut where `quantile` of the positions have been reached.
#'
#' `helper_plot_depth_profile()` plots depth tables directly.
#'
#' @param object A [SCAN2][SCAN2-class] or
#'   [summary.SCAN2][summary.SCAN2-class] object.
#' @param maxdp Highest depth in the depth table. Defaults to the depth at
#'   which the table was clamped (`clamp.dp`).
#' @param keep.zero If `TRUE`, keep positions with depth 0.
#' @param quantile Fraction of positions (along each axis) that the plotted
#'   range covers.
#' @param d A matrix of position counts, single cell depth by bulk depth
#'   starting at 0, such as from [dptab()]. Its dimnames names label the
#'   axes.
#' @param sex.ds A list of such matrices for the sex chromosomes, named by
#'   chromosome; may be empty.
#' @return Called to draw a plot; the return value is not meaningful.
#' @family plotting
#' @template ai-note
#' @export
#' @examples
#' s <- example_scan2(summary=TRUE)
#' plot_depth_profile(s)
#' plot_depth_profile(s, quantile=0.9)
setGeneric("plot_depth_profile", function(object, maxdp, keep.zero=FALSE, quantile=0.99)
    standardGeneric("plot_depth_profile"))
#' @rdname plot_depth_profile
setMethod("plot_depth_profile", "SCAN2", function(object, maxdp, keep.zero=FALSE, quantile=0.99) {
    d <- object@depth.profile$dptab
    if (missing(maxdp))
        maxdp <- object@depth.profile$clamp.dp
    helper_plot_depth_profile(d=d, sex.ds=object@depth.profile$dptabs.sex, maxdp=maxdp, keep.zero=keep.zero, quantile=quantile)
})

#' @rdname plot_depth_profile
setMethod("plot_depth_profile", "summary.SCAN2", function(object, maxdp, keep.zero=FALSE, quantile=0.99) {
    d <- decompress_dt(object@depth.profile$dptab)
    if (missing(maxdp))
        maxdp <- object@depth.profile$clamp.dp
    sex.ds <- setNames(lapply(object@depth.profile$dptabs.sex, decompress_dt),
        names(object@depth.profile$dptabs.sex))
    helper_plot_depth_profile(d=d, sex.ds=sex.ds, maxdp=maxdp, keep.zero=keep.zero, quantile=quantile)
})

#' @rdname plot_depth_profile
#' @export
helper_plot_depth_profile <- function(d, sex.ds, maxdp, keep.zero=FALSE, quantile=0.99) {
    # row and column 1 correspond to 0 depth. these usually completely
    # drown out the rest of the depth signal.
    x=0:maxdp
    y=0:maxdp
    if (!keep.zero) {
        d <- d[-1,][,-1]
        sex.ds <- lapply(sex.ds, function(d) d[-1,][,-1])
        x <- x[-1]
        y <- y[-1]
    }

    # Cut the plot down to XX% (=quantile option) of the genome in each direction
    xmax <- which(cumsum(rowSums(d))/sum(d) >= quantile)[1]
    if (length(xmax) == 0)  # if not found, take the whole thing
        xmax <- maxdp
    ymax <- which(cumsum(colSums(d))/sum(d) >= quantile)[1]
    if (length(ymax) == 0)  # if not found, take the whole thing
        ymax <- maxdp

    if (length(sex.ds) > 0)
        layout(t(1:(1+length(sex.ds))))

    image(x=x, y=y, d, col=viridisLite::viridis(100),
        main='Autosomes',
        xlim=c(0,xmax), ylim=c(0,ymax),
        xlab=paste(names(dimnames(d))[1], '(single cell) depth'),
        ylab=paste(names(dimnames(d))[2], '(buk) depth'))

    # use the same ylims as the autosomes to preserve comparison
    for (i in seq_along(sex.ds)) {
        image(x=x, y=y, sex.ds[[i]], col=viridisLite::viridis(100),
            main=paste0("Sex chrom. ", names(sex.ds)[i]),
            xlim=c(0,xmax), ylim=c(0,ymax),
            xlab=paste(names(dimnames(d))[1], '(single cell) depth'),
            ylab=paste(names(dimnames(d))[2], '(buk) depth'))
    }
}



###############################################################################
# Plot measured sensitivity at hSNPs vs predicted sensitivity from the
# spatial sensitivity model.
###############################################################################

#' Plot predicted against measured somatic sensitivity
#'
#' Checks the spatial sensitivity model: for SNVs and indels, plots the
#' fraction of germline heterozygous training sites actually called
#' (measured sensitivity) against the sensitivity the model predicted from
#' local covariates. Points near the diagonal mean the model predicts well.
#'
#' Genomic windows (tiles, 1 kb by default) are grouped by predicted
#' sensitivity, as in [assess_predicted_somatic_sensitivity()]. Black is the
#' major (more amplified) allele and red the minor allele. Only groups with
#' more than `min.tiles` tiles are drawn: with about one germline het SNP
#' per 1.5 kb in humans, 150 tiles of 1 kb hold roughly 100 hSNPs.
#'
#' A [SCAN2][SCAN2-class] object recomputes the assessment; a
#' [summary.SCAN2][summary.SCAN2-class] object uses the stored one.
#' `helper_plot_sensitivity()` draws one panel from two assessment tables.
#'
#' @param object A [SCAN2][SCAN2-class] or
#'   [summary.SCAN2][summary.SCAN2-class] object with spatial sensitivity
#'   computed.
#' @param min.tiles Minimum number of tiles for a group to be plotted.
#' @param maj,min Assessment tables for the major and minor allele, with
#'   columns `pred`, `sens` and `n` (number of tiles), from
#'   [assess_predicted_somatic_sensitivity()].
#' @param main Panel title.
#' @return Called to draw a plot; the return value is not meaningful.
#' @seealso [plot_sensitivity_covs()] for sensitivity along each covariate.
#' @family plotting
#' @template ai-note
#' @export
#' @examples
#' s <- example_scan2(summary=TRUE)
#' # The tiny example region has few tiles, so lower min.tiles
#' plot_sensitivity(s, min.tiles=10)
setGeneric('plot_sensitivity', function(object, min.tiles=150) standardGeneric('plot_sensitivity'))
#' @rdname plot_sensitivity
setMethod('plot_sensitivity', 'SCAN2', function(object, min.tiles=150) {
    layout(t(1:2))
    for (mt in c('snv', 'indel')) {
        helper_plot_sensitivity(
            maj=assess_predicted_somatic_sensitivity(object, muttype=mt, alleletype='maj'),
            min=assess_predicted_somatic_sensitivity(object, muttype=mt, alleletype='min'),
            min.tiles=min.tiles, main=mt)
    }
})

#' @rdname plot_sensitivity
setMethod('plot_sensitivity', 'summary.SCAN2', function(object, min.tiles=150) {
    layout(t(1:2))
    for (mt in c('snv', 'indel')) {
        helper_plot_sensitivity(
            maj=object@spatial.sensitivity$model.assessment[[paste0(mt, '.maj')]],
            min=object@spatial.sensitivity$model.assessment[[paste0(mt, '.min')]],
            min.tiles=min.tiles, main=mt)
    }
})

# tilewidth=1kb by default. the het germline SNP rate in humans is about 1/1.5kb. so
# to get a min. genomic region containing roughly ~100 hSNPs, need 150kb = 150 tiles.
#' @rdname plot_sensitivity
#' @export
helper_plot_sensitivity <- function(maj, min, main, min.tiles=150) {
    plot(maj[n > min.tiles, .(pred, sens)], lwd=2, type='b', pch=20, col=1, main=main, ylim=0:1,
        xlab="Predicted sensitivity based on local covariates",
        ylab='Actual sensitivity for germline het sites')
    lines(min[n > min.tiles, .(pred, sens)], lwd=2, type='b', pch=20, col=2)
    abline(coef=0:1)
    legend('topleft', lwd=2, col=1:2, legend=c("Major allele", 'Minor allele'))
}



###############################################################################
# Plot covariates of the sensitivity model vs. measured (at hSNPs) and
# predicted (by the sensitivity model) sensitivities.
#
# Because these plots show marginal comparisons of one covariate vs. the
# predicted and sensitivity considering all covariates, it is not surprising
# that the predicted and measured sensitivities do not agree. When binning
# the genome by only one covariate, important information in other covariates
# may not be available.
###############################################################################

#' Plot somatic sensitivity along each covariate
#'
#' For each covariate of the spatial sensitivity model, plots measured
#' sensitivity (at germline het training sites) and predicted sensitivity
#' against the covariate's value, and below it the share of the genome at
#' each value. Use it to see which covariates drive sensitivity and where
#' the model misses.
#'
#' Tiles are binned by one covariate at a time (see [assess_covariate()]).
#' Points are measured and lines predicted sensitivity; black is the major
#' allele and red the minor allele. Because each plot bins by one covariate
#' while the prediction uses all of them, measured and predicted
#' sensitivity are not expected to agree closely. Bins with fewer than
#' `min.tiles` tiles are dropped.
#'
#' A [summary.SCAN2][summary.SCAN2-class] object uses its stored assessment
#' and plots all covariates by default. A [SCAN2][SCAN2-class] object
#' computes the assessment for `covs`, which must then be given.
#' `helper_plot_sensitivity_covs()` plots an assessment table.
#'
#' @param object A [SCAN2][SCAN2-class] or
#'   [summary.SCAN2][summary.SCAN2-class] object with spatial sensitivity
#'   computed.
#' @param covs Covariate names, e.g. `"gp.sd"`, `"abs(gp.mu)"` or
#'   `"mean.sc.dp"`. Optional for summary objects.
#' @param muttype `"snv"` or `"indel"`.
#' @param min.tiles Minimum number of tiles for a bin to be plotted.
#' @param tab A covariate assessment table with columns `cov.name`, `cov`,
#'   `n.tiles` and the measured and predicted sensitivity columns, such as
#'   from [assess_covariate()].
#' @return Called to draw a plot; the return value is not meaningful.
#' @family plotting
#' @template ai-note
#' @export
#' @examples
#' s <- example_scan2(summary=TRUE)
#' plot_sensitivity_covs(s, covs=c("gp.sd", "mean.sc.dp"), min.tiles=10)
#'
#' x <- example_scan2()
#' plot_sensitivity_covs(x, covs="gp.sd", muttype="snv", min.tiles=10)
setGeneric('plot_sensitivity_covs', function(object, covs, muttype=c('snv', 'indel'), min.tiles=150)
    standardGeneric('plot_sensitivity_covs'))
#' @rdname plot_sensitivity_covs
setMethod('plot_sensitivity_covs', 'SCAN2',
    function(object, covs, muttype=c('snv', 'indel'), min.tiles=150) {
    tab <- rbindlist(lapply(covs, function(cov) assess_covariate(object=object, cov=cov)[n.tiles >= min.tiles]))
    if (missing(covs))
        covs <- unique(tab$cov.name)
    else
        tab <- tab[cov.name %in% covs]
    helper_plot_sensitivity_covs(tab=tab, muttype=muttype)
})

#' @rdname plot_sensitivity_covs
setMethod('plot_sensitivity_covs', 'summary.SCAN2',
    function(object, covs, muttype=c('snv', 'indel'), min.tiles=150) {
    tab <- object@spatial.sensitivity$covariate.assessment[n.tiles >= min.tiles]
    if (missing(covs))
        covs <- unique(tab$cov.name)
    else
        tab <- tab[cov.name %in% covs]
    helper_plot_sensitivity_covs(tab=tab, muttype=muttype)
})

#' @rdname plot_sensitivity_covs
#' @export
helper_plot_sensitivity_covs <- function(tab, muttype=c('snv', 'indel'), covs=unique(tab$cov.name)) {
    muttype <- match.arg(muttype)

    layout(matrix(1:(2*length(covs)), nrow=2))
    par(mar=c(5,4,1,1))
    for (this.cov in covs) {
        this.tab <- tab[cov.name == this.cov]

        # names of columns in tab corresponding to predicted and measured sensitivity
        pred.maj <- paste0('pred.', muttype, '.sens.maj')
        pred.min <- paste0('pred.', muttype, '.sens.min')
        measured.maj <- paste0(muttype, '.sens.maj')
        measured.min <- paste0(muttype, '.sens.min')

        # Plot 1: how do measured and predicted sensitivity change w.r.t. covariate?
        plot(this.tab[,.(cov, get(measured.maj))], type='p', pch=20, ylim=0:1, xlab=this.cov, ylab='Sensitivity')
        lines(this.tab[,.(cov, get(pred.maj))])
        points(this.tab[,.(cov, get(measured.min))], pch=20, col=2)
        lines(this.tab[,.(cov, get(pred.min))], col=2)
        legend('bottomright', legend=c('Major allele', 'Minor allele'), col=1:2, pch=20, lwd=1)
        legend('topleft', legend=c('Measured', 'Predicted'), pch=c(20,NA), lwd=c(NA,1))

        # Plot 2: how much of the genome is covered by each covariate value?
        plot(this.tab[,.(cov, 100*n.tiles/sum(n.tiles))], pch=20,
            xlab=this.cov, ylab='Percent of genome')
    }
}




###############################################################################
# Give the user a sense of what would happen if the --target-fdr parameter
# (which controls SCAN2's sensitivity/specificity trade-off) were changed.
#
# The first plot shows how many more mutations would be called. The user
# should understand that more mutations likely means more false positives.
# This plot is non-decreasing.
#
# The second plot helps to understand whether target.fdr (which does not
# formally control FDR) is a (very) roughly reasonable estimate of FDR.
# If target.fdr is close to the real FDR, then the number of true mutations
# called is
#       true mutations = (1 - target.fdr)*(#mutation calls). 
# Further, if target.fdr is a reasonable FDR estimate, then increasing
# target.fdr should increase the two following sensitivities at the same rate:
#       1. increase in the number of somatic mutations recovered (i.e., somatic
#          sensitivity) and
#       2. increase in the number of germline het variants called using
#          the leave-one-out approximation (germline sensitivity)
# Thus, if plot 2 is roughly flat, then target.fdr and true FDR are likely
# linearly related.  Once plot 2 is no longer flat (often occurs at the right
# side of the plot), target.fdr is no longer a reasonable FDR estimator.
###############################################################################

#' Plot how the target FDR changes the calls
#'
#' Shows what would happen if the `--target-fdr` parameter, which sets
#' SCAN2's trade-off between sensitivity and specificity, were changed. Use
#' it to judge whether the chosen target FDR is reasonable.
#'
#' The top panel shows the number of VAF-based calls at each target FDR. It
#' never decreases; more calls likely means more false positives. The
#' bottom panel ("ideal FDR interpretation") shows
#' `(1 - target.fdr) * calls / germline sensitivity`, where germline
#' sensitivity is the fraction of resampled germline training sites that
#' pass. If the target FDR were the true FDR, this would estimate the number
#' of true mutations and stay flat as the target FDR changes. Where the
#' curve stops being flat (usually on the right), the target FDR is no
#' longer a reasonable FDR estimate. The target FDR does not formally
#' control the FDR. A dashed line marks the target FDR used for the calls.
#'
#' The metrics come from [summarize_call_mutations_and_mutburden()]. For a
#' [SCAN2][SCAN2-class] object they are computed on the fly, which repeats
#' mutation calling over a grid of parameters and is slow (about 40 minutes
#' on 30x data); a [summary.SCAN2][summary.SCAN2-class] object stores them.
#' The table holds every combination of the tested `min.sc.dp` and
#' `max.bulk.alt` values, and the plots draw all rows for the mutation type
#' without separating these combinations.
#'
#' `helper_plot_target_fdr_effect()` draws both panels from a metrics table;
#' `helper_plot_ideal_fdr_interpretation()` draws only the bottom one.
#'
#' @param object A [SCAN2][SCAN2-class] or
#'   [summary.SCAN2][summary.SCAN2-class] object with mutations called.
#' @param muttype `"snv"` or `"indel"`.
#' @param tab Rows of the `metrics` table from
#'   [summarize_call_mutations_and_mutburden()] for one mutation type, with
#'   columns `target.fdr`, `n.pass`, `n.resampled.training.pass` and
#'   `total.resampled`.
#' @param selected.target.fdr Target FDR to mark with a dashed line.
#' @return Called to draw a plot; the return value is not meaningful.
#' @seealso [plot_mutburden()] for the effect on the mutation burden.
#' @family plotting
#' @template ai-note
#' @export
#' @examples
#' s <- example_scan2(summary=TRUE)
#' plot_target_fdr_effect(s, muttype="snv")
#' \dontrun{
#' # Slow: recomputes calls over a grid of parameters
#' plot_target_fdr_effect(example_scan2())
#' }
setGeneric('plot_target_fdr_effect', function(object, muttype=c('snv', 'indel'))
    standardGeneric('plot_target_fdr_effect'))
#' @rdname plot_target_fdr_effect
setMethod('plot_target_fdr_effect', 'SCAN2',
    function(object, muttype=c('snv', 'indel'))
{
    this.muttype <- match.arg(muttype)
    tab <- summarize_call_mutations_and_mutburden(object)$metrics[muttype == this.muttype]
    helper_plot_target_fdr_effect(tab, selected.target.fdr=object@call.mutations$target.fdr)
})

#' @rdname plot_target_fdr_effect
setMethod('plot_target_fdr_effect', 'summary.SCAN2',
    function(object, muttype=c('snv', 'indel'))
{
    this.muttype <- match.arg(muttype)
    tab <- object@call.mutations.and.mutburden$metrics[muttype == this.muttype]
    helper_plot_target_fdr_effect(tab, selected.target.fdr=object@call.mutations.and.mutburden$selected.target.fdr)
})

#' @rdname plot_target_fdr_effect
#' @export
helper_plot_target_fdr_effect <- function(tab, selected.target.fdr) {
    #fdr.used <- tab[selected.target.fdr == TRUE]$target.fdr
    layout(1:2)
    plot(tab[target.fdr < 1,.(target.fdr, n.pass)],
        type='b', pch=20, log='x',
        xlab='--target-fdr parameter (log-scale)',
        ylab='SCAN2 VAF-based calls',
        main=paste('Number of VAF-based calls'))
    abline(v=selected.target.fdr, lty='dashed')
    helper_plot_ideal_fdr_interpretation(tab=tab, selected.target.fdr=selected.target.fdr)
}

#' @rdname plot_target_fdr_effect
#' @export
helper_plot_ideal_fdr_interpretation <- function(tab, selected.target.fdr) {
    plot(tab[target.fdr < 1/2,.(target.fdr, (1-target.fdr)*n.pass / (n.resampled.training.pass/total.resampled))],
        type='b', pch=20, log='x',
        xlab='--target-fdr parameter (log-scale)',
        ylab='(1-FDR) * (Somatic mutations) / naive sensitivity',
        main='Ideal FDR interpretation')
    abline(v=selected.target.fdr, lty='dashed')
}


###############################################################################
# Show how SCAN2's total mutation burden extrapolation would change if the
# --target-fdr parameter were changed.
#
# TODO: would be nice to make a similar plot but changing min.sc.dp.
###############################################################################

#' Plot how the target FDR changes the mutation burden
#'
#' Shows how SCAN2's extrapolated total mutation burden would change if the
#' `--target-fdr` parameter were changed. A burden that stays stable over a
#' range of target FDRs is more trustworthy. A dashed line marks the target
#' FDR used for the calls.
#'
#' The burdens come from [summarize_call_mutations_and_mutburden()]: on the
#' fly (slow) for a [SCAN2][SCAN2-class] object, stored for a
#' [summary.SCAN2][summary.SCAN2-class] object. As in
#' [plot_target_fdr_effect()], all tested `min.sc.dp` and `max.bulk.alt`
#' combinations are drawn together. If no burden could be estimated (for
#' example too few germline sites), the plot stops with an error about
#' `ylim`.
#'
#' `helper_plot_mutburden()` plots a metrics table.
#'
#' @inheritParams plot_target_fdr_effect
#' @param tab Rows of the `metrics` table from
#'   [summarize_call_mutations_and_mutburden()] for one mutation type, with
#'   columns `target.fdr` and `burden`.
#' @param selected.fdr Target FDR to mark with a dashed line.
#' @return Called to draw a plot; the return value is not meaningful.
#' @family plotting
#' @template ai-note
#' @export
#' @examples
#' # A toy metrics table
#' tab <- data.table::data.table(target.fdr=10^seq(-4, -1, length.out=7),
#'     burden=c(300, 450, 600, 700, 760, 800, 900))
#' helper_plot_mutburden(tab, selected.fdr=0.01)
#' \dontrun{
#' # Needs a summary of a cell with a valid burden; the tiny example has
#' # too few germline sites to estimate one.
#' plot_mutburden(my.summary, muttype="snv")
#' }
setGeneric('plot_mutburden', function(object, muttype=c('snv', 'indel'))
    standardGeneric('plot_mutburden'))
#' @rdname plot_mutburden
setMethod('plot_mutburden', 'SCAN2',
    function(object, muttype=c('snv', 'indel'))
{
    this.muttype <- match.arg(muttype)
    ret <- summarize_call_mutations_and_mutburden(object)
    helper_plot_mutburden(ret$metrics[muttype == this.muttype],
        selected.fdr=ret$selected.target.fdr)
})

#' @rdname plot_mutburden
setMethod('plot_mutburden', 'summary.SCAN2',
    function(object, muttype=c('snv', 'indel'))
{
    this.muttype <- match.arg(muttype)
    tab <- object@call.mutations.and.mutburden$metrics[muttype == this.muttype]
    helper_plot_mutburden(tab, selected.fdr=object@call.mutations.and.mutburden$selected.target.fdr)
})

# this.muttype - don't name this "muttype" because that matches a column name in
# the table. haven't figured out how to make data.table differentiate between a
# column name and variable in the calling env.
#' @rdname plot_mutburden
#' @export
helper_plot_mutburden <- function(tab, selected.fdr) {
    plot(tab[target.fdr < 1,.(target.fdr, burden)],
        type='b', pch=20, log='x',
        xlab='--target-fdr parameter (log-scale)',
        ylab='Mutation burden',
        main=paste('SCAN2 total extrapolated burden'))
    abline(v=selected.fdr, lty='dashed')
}


###############################################################################
# Plot GC content bias.
###############################################################################

#' Plot GC content bias of read depth
#'
#' Plots the cell's read depth against the GC content of large genomic
#' bins, with the GC bias curve from [gc_bias()]. Strong curvature means
#' amplification or sequencing favored GC-rich or GC-poor DNA.
#'
#' With `separate=TRUE`, each cell gets its own panel: a smoothed scatter of
#' log2 read count ratio per GC fraction (from
#' `binned_counts(x, type="ratio", along="gc")`, floored at -6), with the
#' bias curve in red and shared axes. With `separate=FALSE`, only the bias
#' curves are drawn, overlaid in one panel. Single objects default to
#' `separate=TRUE` and lists to `separate=FALSE`.
#'
#' A [SCAN2][SCAN2-class] object computes the binned counts on the fly; a
#' [summary.SCAN2][summary.SCAN2-class] object stores them.
#' `helper_plot_gc_bias()` plots precomputed matrices.
#'
#' @param x A [SCAN2][SCAN2-class] or [summary.SCAN2][summary.SCAN2-class]
#'   object, or a non-empty list whose elements are all `SCAN2` or all
#'   `summary.SCAN2` objects.
#' @param separate If `TRUE`, one panel per cell with the binned data; if
#'   `FALSE`, overlaid bias curves only.
#' @param gc.bias A matrix from [gc_bias()]: GC fraction, then one column
#'   per cell.
#' @param binned.counts A matrix from
#'   `binned_counts(x, type="ratio", along="gc")`, with the same columns.
#' @param max.nrow Maximum number of panels per column with
#'   `separate=TRUE`.
#' @param ... Passed to [graphics::smoothScatter()] or
#'   [graphics::matplot()].
#' @return Called to draw a plot; the return value is not meaningful.
#' @family plotting
#' @template ai-note
#' @export
#' @examples
#' s <- example_scan2(summary=TRUE)
#' plot_gc_bias(s)
#' plot_gc_bias(list(s, s))
setGeneric('plot_gc_bias', function(x, separate=TRUE, ...) standardGeneric('plot_gc_bias'))
#' @rdname plot_gc_bias
setMethod('plot_gc_bias', 'SCAN2', function(x, separate=TRUE, ...) {
    helper_plot_gc_bias(gc_bias(x), binned.counts=binned_counts(x, type='ratio', along='gc'), separate=separate, ...)
})

#' @rdname plot_gc_bias
setMethod('plot_gc_bias', 'summary.SCAN2', function(x, separate=TRUE, ...) {
    helper_plot_gc_bias(gc_bias(x), binned.counts=binned_counts(x, type='ratio', along='gc'), separate=separate, ...)
})

#' @rdname plot_gc_bias
setMethod('plot_gc_bias', 'list', function(x, separate=FALSE, ...) {
    check_scan2_list(x)

    helper_plot_gc_bias(gc_bias(x), binned.counts=binned_counts(x, type='ratio', along='gc'), separate=separate, ...)
})

#' @rdname plot_gc_bias
#' @export
helper_plot_gc_bias <- function(gc.bias, binned.counts, separate=FALSE, max.nrow=3, ...) {
    if (separate && ncol(gc.bias) > 2) {
        # 0 prevents plotting in layout()
        lm <- matrix(rep(0, ncol(gc.bias)-1), nrow=min(ncol(gc.bias)-1, max.nrow))
        lm[1:(ncol(gc.bias)-1)] <- 1:(ncol(gc.bias)-1)
        layout(lm)
    }

    if (separate == TRUE) {
        x.axis <- binned.counts[,1]
        binned.counts <- binned.counts[,-1,drop=FALSE]
        binned.counts <- apply(log2(binned.counts), 2, function(col) pmax(col, -6))
        oldpar <- par(mar=c(4,4,0.5,0.5))
        # use uniform axes
        ylim <- range(binned.counts)  # don't use pretty here
        xlim <- range(pretty(range(x.axis)))
        for (i in 1:(ncol(gc.bias)-1)) {
            smoothScatter(x.axis, binned.counts[,i],
                xlim=xlim, ylim=ylim,
                xlab='GC content of bin', ylab='log2(read count ratio)', ...)
            lines(gc.bias[,c(1,i+1)], lwd=2, col=2)
            legend('topright', legend=colnames(gc.bias)[i+1])
        }
        par(oldpar)
    } else {
        matplot(gc.bias[,1], gc.bias[,-1],
            type='l', lwd=2, lty='solid',
            xlab='GC content of bin', ylab='log2(read count ratio)', ...)
    }
}



###############################################################################
# Plot the depth profiles of 100kb "variable width" bins.  These plots are used
# to judge amplification quality, not to call somatic CNVs like one might
# expect.
###############################################################################

#' Plot binned read depth and copy number along the genome
#'
#' Plots a cell's read depth in large, variable-width bins along the genome
#' (typically 100 kb for output from the SCAN2 pipeline; see
#' [binned_counts()]), chromosome by chromosome, with the segmented integer
#' copy number in red. These plots are meant to judge amplification
#' quality, not to call somatic copy number changes.
#'
#' `type` picks what is plotted (see [binned_counts()]):
#' * `"cnv"` (default): approximate copy number, y axis 0 to 6.
#' * `"ratio"` or `"ratio.gcnorm"`: log2 of the read depth ratio, before or
#'   after GC correction, y axis from -log2(3) to log2(3) (copy number about
#'   0 to 6); the copy number line is shown as log2(copy number / 2).
#' * `"count"`: raw read counts, y axis from 0 to the 99th percentile; no
#'   copy number line.
#'
#' Chromosomes alternate black and grey. Points outside the y range are
#' drawn at its edge as open circles. For a list, one panel per cell, in
#' columns of at most `max.nrow` panels. The `type` default of the methods
#' is `"cnv"`.
#'
#' A [SCAN2][SCAN2-class] object collapses, corrects and segments the bins
#' on the fly; a [summary.SCAN2][summary.SCAN2-class] object stores them.
#' `helper_plot_binned_counts()` plots one binned count table.
#'
#' @param x A [SCAN2][SCAN2-class] or [summary.SCAN2][summary.SCAN2-class]
#'   object, or a non-empty list whose elements are all `SCAN2` or all
#'   `summary.SCAN2` objects.
#' @param type `"cnv"`, `"count"`, `"ratio"` or `"ratio.gcnorm"`; see
#'   Details.
#' @param max.nrow Maximum number of panels per column for a list.
#' @param binned.counts A binned count table with columns `chr`, the column
#'   for `type` (`garvin.ratio.gcnorm.ploidy` for `"cnv"`) and optionally
#'   `garvin.seg.integer`, such as `summarize_binned_counts(x)$sc`.
#' @param sample.name Label shown in the top left.
#' @param ylim,ylab y-axis limits and label; defaults depend on `type`.
#'   `ylim` is ignored for `type="count"`.
#' @param nrow Not used.
#' @param ... Passed to [graphics::plot()].
#' @return Called to draw a plot; the return value is not meaningful.
#' @family plotting
#' @template ai-note
#' @export
#' @examples
#' s <- example_scan2(summary=TRUE)
#' plot_binned_counts(s)
#' plot_binned_counts(s, type="ratio.gcnorm")
#' plot_binned_counts(list(s, s), type="count")
setGeneric('plot_binned_counts', function(x, type=c('count', 'ratio', 'ratio.gcnorm', 'cnv'), max.nrow=7) standardGeneric('plot_binned_counts'))
#' @rdname plot_binned_counts
setMethod('plot_binned_counts', 'SCAN2',
    function(x, type=c('cnv', 'count', 'ratio', 'ratio.gcnorm'), max.nrow=7)
{
    bc <- summarize_binned_counts(x, quiet=FALSE)$sc
    helper_plot_binned_counts(bc, sample.name=x@single.cell, type=type, nrow=max.nrow)
})

#' @rdname plot_binned_counts
setMethod('plot_binned_counts', 'summary.SCAN2',
    function(x, type=c('cnv', 'count', 'ratio', 'ratio.gcnorm'), max.nrow=7)
{
    helper_plot_binned_counts(x@binned.counts$sc, sample.name=x@single.cell, type=type, nrow=max.nrow)
})

#' @rdname plot_binned_counts
setMethod('plot_binned_counts', 'list',
    function(x, type=c('cnv', 'count', 'ratio', 'ratio.gcnorm'), max.nrow=7)
{
    check_scan2_list(x)

    nrow <- min(length(x), max.nrow)
    layout(matrix(1:(ceiling(length(x)/nrow)*nrow), nrow=nrow))
    for (object in x)
        helper_plot_binned_counts(object@binned.counts$sc, sample.name=object@single.cell, type=type, nrow=nrow)
})

#' @rdname plot_binned_counts
#' @export
helper_plot_binned_counts <- function(binned.counts, sample.name, ylim, ylab, nrow=1, type=c('cnv', 'count', 'ratio', 'ratio.gcnorm'), ...) {
    chrs.in.order <- binned.counts[!duplicated(chr)]$chr
    type <- match.arg(type)

    colmap <- setNames(head(rep(c('black','#666666'), length(chrs.in.order)), length(chrs.in.order)),
        chrs.in.order)

    # cns: 2 = diploid
    cns <- rep(NA, nrow(binned.counts))
    if ('garvin.seg.integer' %in% names(binned.counts)) {
        cns <- binned.counts$garvin.seg.integer
    }

    if (type == 'cnv') {
        if (missing(ylim))
            ylim <- c(0, 6)
        points <- binned.counts[['garvin.ratio.gcnorm.ploidy']]
        if (missing(ylab)) ylab <- 'Copy number'
    } else {
        points <- binned.counts[[type]]
        if (type == 'ratio' || type == 'ratio.gcnorm') {
            points <- log2(points)
            cns <- log2(ifelse(cns == 0, -log2(3), cns/2))
            if (missing(ylim))
                ylim <- c(-log2(3),log2(3))      # corresponds to [~0, 6]
            if (missing(ylab)) ylab <- 'log2(read depth ratio)'
        } else {
            # Attempt a useful default: trim top and bottom 10%
            ylim <- range(pretty(quantile(points, probs=c(0.00, 0.99), na.rm=TRUE)))
            if (missing(ylab)) ylab <- 'Read count'
        }
    }

    oldpar <- par(mar=c(1,4,1/2,1))
    restricted.points <- pmin(pmax(points, ylim[1]), ylim[2])
    plot(restricted.points,
        col=colmap[binned.counts$chr],
        pch=ifelse(points == restricted.points, 16, 1),
        cex=1/2,
        xaxt='n', xaxs='i',
        ylim=ylim,
        ylab=ylab, ...)
    abline(v=which(c(binned.counts$chr, NA) != c(NA, binned.counts$chr)), col='#AAAAAA')

    axis.posns <- c(0, cumsum(binned.counts[,.(pos=nrow(.SD)),by=chr]$pos))
    # adj=(0, 0.3) - nudge up slightly
    #text(y=ylim[1], x=axis.posns[-length(axis.posns)] + diff(axis.posns)/2, labels=chrs.in.order, adj=c(0.5, 1.0)) #, pos=3)
    axis(side=1, line=-1, tick=FALSE, at=axis.posns[-length(axis.posns)] + diff(axis.posns)/2, labels=chrs.in.order)

    if (type != 'count') {
        lines(cns, lwd=2, col=2)
    }

    legend('topleft', bty='n', legend=sample.name)
    par(oldpar)
}



###############################################################################
# Plot the allele balance distribution.
###############################################################################

#' Plot the allele balance distribution
#'
#' Plots the density of observed VAFs (`type="af"`) or of the model's
#' allele balance estimates (`type="ab"`) at germline heterozygous SNP
#' training sites, from [ab_distn()]. A well-balanced amplification gives a
#' peak near 0.5; a wide or flat distribution means strong allelic
#' imbalance.
#'
#' A list of objects is drawn as one curve per cell (thinner lines when
#' there are more than five). `helper_plot_ab_distn()` plots a matrix from
#' [ab_distn()]. [stats::density()] may warn that the bandwidth ignores the
#' weights; this is expected.
#'
#' @param x A [SCAN2][SCAN2-class] or [summary.SCAN2][summary.SCAN2-class]
#'   object, or a non-empty list whose elements are all `SCAN2` or all
#'   `summary.SCAN2` objects.
#' @param type `"af"` for observed VAF or `"ab"` for the allele balance
#'   estimate.
#' @param abmat A matrix from [ab_distn()]: the grid, then one density
#'   column per cell.
#' @param ... Passed to [graphics::matplot()].
#' @return Called to draw a plot; the return value is not meaningful.
#' @family plotting
#' @template ai-note
#' @export
#' @examples
#' s <- example_scan2(summary=TRUE)
#' plot_ab_distn(s)
#' plot_ab_distn(list(s, s), type="ab", col=1:2)
setGeneric('plot_ab_distn', function(x, type=c('af', 'ab'), ...) standardGeneric('plot_ab_distn'))
#' @rdname plot_ab_distn
setMethod('plot_ab_distn', 'SCAN2', function(x, type=c('af', 'ab'), ...) {
    helper_plot_ab_distn(ab_distn(x, type), ...)
})

#' @rdname plot_ab_distn
setMethod('plot_ab_distn', 'summary.SCAN2', function(x, type=c('af', 'ab'), ...) {
    helper_plot_ab_distn(ab_distn(x, type), ...)
})

#' @rdname plot_ab_distn
setMethod('plot_ab_distn', 'list', function(x, type=c('af', 'ab'), ...) {
    check_scan2_list(x)

    helper_plot_ab_distn(ab_distn(x, type=type), ...)
})

#' @rdname plot_ab_distn
#' @export
helper_plot_ab_distn <- function(abmat, ...) {
    lwd <- ifelse(ncol(abmat) > 5, 1, 2)
    # The x values are the same across `ablist' because density() is applied
    # with n=512 and from=0, to=1, so exactly the same range is used.
    matplot(abmat[,1], abmat[,-1],
        bty='l', lwd=lwd, lty='solid', type='l',
        xlab=toupper(colnames(abmat)[1]), ylab='Density', ...)
}


###############################################################################
# Plot the depth distribution of only the single cell. See plot_depth_profile
# for a (single cell DP x bulk DP) plot.
###############################################################################

#' Plot the single cell depth distribution
#'
#' Plots the number of genomic bases at each sequencing depth in the single
#' cell, from [dp_distn()], with a dot at each cell's mean depth. Depth 0 is
#' left out and the x axis ends at the largest 75th depth percentile among
#' the cells.
#'
#' A list of objects is drawn as one curve per cell. See
#' [plot_depth_profile()] for single cell depth against bulk depth.
#' `helper_plot_dp_distn()` plots a matrix from [dp_distn()].
#'
#' @param x A [SCAN2][SCAN2-class] or [summary.SCAN2][summary.SCAN2-class]
#'   object, or a non-empty list whose elements are all `SCAN2` or all
#'   `summary.SCAN2` objects.
#' @param dpmat A matrix from [dp_distn()]: depth (from 0), then one column
#'   of base counts per cell.
#' @param ... Passed to [graphics::matplot()] and [graphics::points()].
#' @return Called to draw a plot; the return value is not meaningful.
#' @family plotting
#' @template ai-note
#' @export
#' @examples
#' s <- example_scan2(summary=TRUE)
#' plot_dp_distn(s)
setGeneric('plot_dp_distn', function(x, ...) standardGeneric('plot_dp_distn'))
#' @rdname plot_dp_distn
setMethod('plot_dp_distn', 'SCAN2', function(x, ...) {
    helper_plot_dp_distn(dp_distn(x), ...)
})

#' @rdname plot_dp_distn
setMethod('plot_dp_distn', 'summary.SCAN2', function(x, ...) {
    helper_plot_dp_distn(dp_distn(x), ...)
})

#' @rdname plot_dp_distn
setMethod('plot_dp_distn', 'list', function(x, ...) {
    check_scan2_list(x)


    helper_plot_dp_distn(dp_distn(x), ...)
})

#' @rdname plot_dp_distn
#' @export
helper_plot_dp_distn <- function(dpmat, ...) {
    lwd <- ifelse(ncol(dpmat) > 5, 1, 2)
    mean.dps <- apply(dpmat, 2, function(col) sum(0:(length(col)-1)*col)/sum(col))
    # Find the 75th percentile of depth for each sample. Use the max among those
    qs <- apply(dpmat[-1,-1,drop=FALSE], 2, function(dps) which(cumsum(dps) >= 0.75*sum(dps))[1])
    xlim <- c(0, max(qs))
    matplot(dpmat[-1,1], dpmat[-1,-1],
        bty='l', lwd=lwd, lty='solid', type='l',
        xlab='Sequencing depth', ylab='Bases', xlim=xlim, ...)
    means.xy <- cbind(round(mean.dps), dpmat[cbind(1+round(mean.dps), seq_len(ncol(dpmat)))])[-1,,drop=FALSE]
    colnames(means.xy) <- c('x', 'y')
    points(means.xy, pch=20, ...) #col=1:6)
}


###############################################################################
# Plot the MAPD curve(s)
###############################################################################

#' Plot MAPD, a measure of amplification uniformity
#'
#' Plots the median absolute pairwise difference (MAPD) of the cell's
#' binned read depth, from [mapd()]. Lower MAPD means more uniform
#' amplification.
#'
#' With `type="curve"`, MAPD is drawn against bin size (log scale), one line
#' per cell. With `type="canonical"`, a bar plot shows one MAPD per cell,
#' with the cell names below the bars. Currently `type="canonical"` fails
#' for a single object; use a list.
#'
#' `helper_plot_mapd()` plots the output of [mapd()].
#'
#' @param x A [SCAN2][SCAN2-class] or [summary.SCAN2][summary.SCAN2-class]
#'   object, or a non-empty list whose elements are all `SCAN2` or all
#'   `summary.SCAN2` objects.
#' @param type `"curve"` for MAPD by bin size or `"canonical"` for one
#'   value per cell.
#' @param mapds Output of [mapd()] with the same `type`.
#' @param ... Passed to [graphics::matplot()] or [graphics::barplot()].
#' @return Called to draw a plot; the return value is not meaningful.
#' @family plotting
#' @template ai-note
#' @export
#' @examples
#' s <- example_scan2(summary=TRUE)
#' plot_mapd(s)
#' plot_mapd(list(s, s), type="canonical")
setGeneric('plot_mapd', function(x, type=c('curve', 'canonical'), ...) standardGeneric('plot_mapd'))
#' @rdname plot_mapd
setMethod('plot_mapd', 'SCAN2', function(x, type=c('curve', 'canonical'), ...) {
    helper_plot_mapd(mapd(x, type), type=type, ...)
})

#' @rdname plot_mapd
setMethod('plot_mapd', 'summary.SCAN2', function(x, type=c('curve', 'canonical'), ...) {
    helper_plot_mapd(mapd(x, type), type=type, ...)
})

#' @rdname plot_mapd
setMethod('plot_mapd', 'list', function(x, type=c('curve', 'canonical'), ...) {
    check_scan2_list(x)

    helper_plot_mapd(mapd(x, type=type), type=type, ...)
})

#' @rdname plot_mapd
#' @export
helper_plot_mapd <- function(mapds, type=c('curve', 'canonical'), ...) {
    type <- match.arg(type)
    if (type == 'curve') {
        lwd <- ifelse(ncol(mapds) > 5, 1, 2)
        matplot(mapds[,'binsize'], mapds[,-1],
            bty='l', log='x', lwd=lwd, lty='solid', type='l',
            xlab='Bin size (log scale)', ylab='MAPD', ...)
    } else if (type == 'canonical') {
        # Rough: say one line height is equal to M width
        emsize <- strwidth('M', units='inches', cex=3/4)
        label.size <- max(c(4, sapply(names(mapds)[-1], strwidth, units='inches', cex=3/4)/emsize))
        oldpar <- par(mar=c(label.size, 4, 1, 1))
        barplot(mapds, las=3, ylab='MAPD', xlab='', cex.names=3/4, ...)
        par(mar=oldpar)
    }
}



###############################################################################
# Plot an overview of mutation signature rescue
###############################################################################

#' Plot an overview of mutation signature-based rescue
#'
#' Summarizes signature-based rescue (see [mutsig_rescue()]) in one figure:
#' the spectra of VAF-based calls, rescued calls and rejected rescue
#' candidates, the true-mutation and artifact spectra used by the rescue,
#' and a scatter of rescued and rejected counts against passing counts per
#' cell (with the diagonal). The cell name, or the number of cells for a
#' list, is printed on top.
#'
#' Spectra are SBS96 for `muttype="snv"` and ID83 for `"indel"`, drawn with
#' [plot_sbs96()] or [plot_id83()]. For a list, the true and artifact
#' spectra are taken from the first object, assuming all cells were rescued
#' together in one batch.
#'
#' Rescue must have been run on the objects; otherwise the plot fails.
#' `helper_plot_mutsig_rescue()` draws the figure from objects and one
#' rescue result.
#'
#' @param x A [SCAN2][SCAN2-class] or [summary.SCAN2][summary.SCAN2-class]
#'   object, or a non-empty list whose elements are all `SCAN2` or all
#'   `summary.SCAN2` objects, with signature-based rescue applied.
#' @param muttype `"snv"` or `"indel"`.
#' @param mutsig.rescue One element of the `mutsig.rescue` slot, with
#'   `true.sig` and `artifact.sig` spectra.
#' @return Called to draw a plot; the return value is not meaningful.
#' @family plotting
#' @template ai-note
#' @export
#' @examples
#' \dontrun{
#' # Needs objects processed by mutsig_rescue(); the example object is not
#' plot_mutsig_rescue(rescued.summary, muttype="snv")
#' plot_mutsig_rescue(list.of.rescued.summaries, muttype="indel")
#' }
setGeneric('plot_mutsig_rescue', function(x, muttype=c('snv', 'indel')) standardGeneric('plot_mutsig_rescue'))
#' @rdname plot_mutsig_rescue
setMethod('plot_mutsig_rescue', 'SCAN2', function(x, muttype=c('snv', 'indel')) {
    muttype <- match.arg(muttype)
    helper_plot_mutsig_rescue(x=x, mutsig.rescue=x@mutsig.rescue[[muttype]], muttype=muttype)
})

#' @rdname plot_mutsig_rescue
setMethod('plot_mutsig_rescue', 'summary.SCAN2', function(x, muttype=c('snv', 'indel')) {
    muttype <- match.arg(muttype)
    helper_plot_mutsig_rescue(x=x, mutsig.rescue=x@mutsig.rescue[[muttype]], muttype=muttype)
})

#' @rdname plot_mutsig_rescue
setMethod('plot_mutsig_rescue', 'list', function(x, muttype=c('snv', 'indel')) {
    muttype <- match.arg(muttype)
    check_scan2_list(x)

    # Assumes the whole list comes from the same batch.  No perfect way
    # to assert that.
    helper_plot_mutsig_rescue(x, mutsig.rescue=x[[1]]@mutsig.rescue[[muttype]], muttype=muttype)
})

#' @rdname plot_mutsig_rescue
#' @export
helper_plot_mutsig_rescue <- function(x, mutsig.rescue, muttype=c('snv', 'indel')) {
    muttype <- match.arg(muttype)

    if (muttype == 'snv')
        plot.fn <- plot_sbs96
    else
        plot.fn <- plot_id83

    p <- passing(x, muttype=muttype)
    r <- rescued(x, muttype=muttype)
    rc <- rescue_candidates(x, muttype=muttype)[rescue == FALSE]

    a <- rbindlist(list(p, r, rc))

    # counts
    d <- a[,.(n.pass=sum(pass), n.rescue=sum(rescue), n.rejected=sum(rescue.candidate & !rescue)),by=sample] 

    layout(matrix(c(1:5,0,6,6,6),ncol=3))
    oldpar <- par(oma=c(0,0,1.5,0))
    plot.fn(p, title='VAF-based calls')
    plot.fn(r, title='Signature rescued calls')
    plot.fn(rc, title='Rejected signature-rescue candidates')
    plot.fn(mutsig.rescue$true.sig, title='True spectrum (from data)')
    # artifact.sig is not saved as class=table, but is in the correct order
    plot.fn(t(t(mutsig.rescue$artifact.sig)), title='Artifact spectrum')

    # #passing vs. #rescued and #rejected
    #par(oldpar)
    matplot(d$n.pass, d[,.(n.rescue,n.rejected)],
        type='p', pch=20, bty='n',
        xlab='#passing calls', ylab='#rescued or rejected')
    abline(coef=0:1)
    legend('topleft', legend=c('Rescued', 'Rejected'), pch=20, col=1:2, bty='n')

    title <- ifelse(is(x, 'list') & length(x) > 1, paste(length(x), 'cells'), name(x)[1])
    mtext(title, side=3, outer=TRUE)
}


###############################################################################
# UpSet plot of shared mutation counts
###############################################################################

#' Plot mutations shared between cells
#'
#' Draws an UpSet plot of somatic mutations found in more than one cell:
#' each bar counts the sites shared by one combination of cells. Use it to
#' spot clonal mutations or cross-contamination. "Shared" needs several
#' cells, so there is only a method for lists.
#'
#' Shared sites come from [shared()]; a site listed on several rows is
#' counted once. Combinations are sorted by size and
#' only the largest `max.intersects` (100) are shown, with a warning. If no
#' mutations are shared, an empty plot says so. Uses [UpSetR::upset()].
#'
#' `helper_plot_shared()` plots a table of shared sites.
#'
#' @param x A non-empty list whose elements are all [SCAN2][SCAN2-class] or
#'   all [summary.SCAN2][summary.SCAN2-class] objects.
#' @param muttype `"both"`, `"snv"` or `"indel"`.
#' @param method `"calls"` or `"classifier"`: how sharing is determined;
#'   see [shared()].
#' @param tab A table of shared sites, such as from [shared()], with
#'   columns `chr`, `pos`, `refnt`, `altnt` and `samples` (the cells sharing
#'   the site, joined by `&`).
#' @param max.intersects Maximum number of cell combinations to show.
#' @return Called to draw a plot. Invisibly returns the table of shared
#'   sites (`tab`).
#' @family plotting
#' @template ai-note
#' @export
#' @examples
#' s <- example_scan2(summary=TRUE)
#' plot_shared(list(s, s))   # the example cell shares nothing
#'
#' # A toy table of shared sites
#' tab <- data.table::data.table(chr="1", pos=1:4, refnt="A", altnt="C",
#'     samples=c("cellA&cellB", "cellA&cellB", "cellB&cellC", "cellA&cellB&cellC"))
#' helper_plot_shared(tab)
setGeneric('plot_shared', function(x, muttype=c('both', 'snv', 'indel'), method=c('calls', 'classifier')) standardGeneric('plot_shared'))

# "shared" does not make sense applied to individual SCAN2 or summary objects
#' @rdname plot_shared
setMethod('plot_shared', 'list', function(x, muttype=c('both', 'snv', 'indel'), method=c('calls', 'classifier')) {
    check_scan2_list(x)

    helper_plot_shared(shared(x, muttype=muttype, method=method))
})

#' @rdname plot_shared
#' @export
helper_plot_shared <- function(tab, max.intersects=100) {
    if (nrow(tab) == 0) {
        plot(0, pch=NA, xaxt='n', yaxt='n', bty='n', xlab='', ylab='')
        legend('center', legend='No shared mutations found')
    } else {
        # Shared tables can have >1 row per shared site
        samples <- tab[, .(samples=samples[1]), by=.(chr, pos, refnt, altnt)]$samples
        x <- sort(table(samples), decreasing=TRUE)
        if (length(x) > max.intersects)
            warning(paste("truncating to the", max.intersects, "largest intersections"))

        x <- head(x, max.intersects)
        xsets <- unique(unlist(strsplit(names(x), '&')))
        # set the ratio of the top barplot to the bottom grid.  start with
        # a 60%/40% split, scaling up to a 30%/70% split when 30 or more
        # intersections exist
        mb.size <- 0.4 + 0.3*min(30, length(xsets))/30
        p <- UpSetR::upset(UpSetR::fromExpression(x), sets=xsets, nintersects=length(x),
            keep.order=TRUE, mb.ratio=c(1-mb.size, mb.size),
            text.scale=c(1,1,1,1,1,1.5))
        print(p)
    }
    invisible(tab)
}
