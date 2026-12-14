# given two data frames of somatic and germline locations, annotate
# the somatic data frame with the position of the nearest germline entry.

#' Position of the nearest germline site to each somatic site
#'
#' For each site in `som`, finds the closest site in `germ` on the same
#' chromosome. Used by [resample_germline()] to measure how far somatic
#' candidates are from germline heterozygous SNPs.
#'
#' `germ` must be sorted by position within each chromosome. Ties go to the
#' germline site on the left. Sites on a chromosome with no germline sites,
#' and sites to the right of the last germline site on their chromosome,
#' get `NA`. [compute_nearest()] is a faster data.table version that
#' measures distances within one table.
#'
#' @param som A data.frame of somatic sites with columns `chr` and `pos`.
#' @param germ A data.frame of germline sites with columns `chr` and `pos`,
#'   sorted by position.
#' @param chrs Chromosomes to process; sites on other chromosomes get `NA`.
#' @return `som` with a column `nearest.het` added: the position (not the
#'   distance) of the nearest germline site.
#' @family allele balance model: estimates at candidate sites
#' @keywords internal
#' @template ai-note
#' @export
#' @examples
#' som <- data.frame(chr=c("1", "1", "2"), pos=c(150, 900, 40))
#' germ <- data.frame(chr=c("1", "1", "1", "2"), pos=c(100, 200, 1000, 10))
#' find_nearest_germline(som, germ, chrs=c("1", "2"))   # NA: right of the last site
find_nearest_germline <- function (som, germ, chrs) {
    som$nearest.het <- NA
    for (chr in chrs) {
        gpos <- germ$pos[germ$chr == chr]
        spos <- som$pos[som$chr == chr]
        gidx <- findInterval(spos, gpos)
        gidx[gidx==0] <- 1  # somatic is to the left of lowest germline, so
                            # the lowest germline is the nearest
        nearest.idx <- ifelse(abs(gpos[gidx] - spos) <= abs(gpos[gidx + 
            1] - spos), gidx, gidx + 1)
        som$nearest.het[som$chr == chr] <- gpos[nearest.idx]
    }
    som
}

# d is a vector of distances to the nearest hSNP

#' Histogram of distances to the nearest germline SNP
#'
#' Bins distances into a 50-break histogram whose densities sum to 1. Used
#' by [resample_germline()], which passes log10 distances, so the default
#' range of 1 to 5 covers 10 bp to 100 kb.
#'
#' @param d Numeric vector of (log10) distances to the nearest heterozygous
#'   SNP.
#' @param min,max Only values in `[min, max]` are binned.
#' @return A `histogram` object from [graphics::hist()] whose `density`
#'   element has been rescaled to sum to 1 (a probability per bin rather
#'   than a density).
#' @family allele balance model: estimates at candidate sites
#' @keywords internal
#' @template ai-note
#' @export
#' @examples
#' set.seed(1)
#' h <- get_distance_distn(log10(rexp(1000, rate=1/2000)))
#' sum(h$density)
#' plot(h$mids, h$density, type="h", xlab="log10 distance", ylab="probability")
get_distance_distn <- function(d, min=1, max=5) {
    h <- hist(d[d >= min & d <= max], breaks=50, plot=FALSE)
    h$density <- h$density / sum(h$density)
    h
}


muttype.map <- c(
    'A>C'='T>G',
    'A>G'='T>C',
    'A>T'='T>A',
    'C>A'='C>A',
    'C>G'='C>G',
    'C>T'='C>T',
    'G>A'='C>T',
    'G>C'='C>G',
    'G>T'='C>A',
    'T>A'='T>A',
    'T>C'='T>C',
    'T>G'='T>G'
)

#' SBS96 channel of single base substitutions
#'
#' Looks up the trinucleotide context of each SNV in the reference genome
#' and returns its channel in the standard 96-channel single base
#' substitution (SBS96) classification, e.g. `"ACA:C>A"`. Used to annotate
#' SNVs in the integrated table and permuted mutations.
#'
#' Substitutions are written from the pyrimidine (C or T) reference base:
#' for a G or A reference, both the substitution and the context are
#' reverse complemented. Only one-base `refnt` and `altnt` are supported;
#' anything else gives `NA`, as does a `refnt` that does not match the
#' genome.
#'
#' @param df A data.frame with columns `chr`, `pos`, `refnt` and `altnt`.
#'   If given, the separate vectors are ignored.
#' @param chr,pos,refnt,altnt Vectors of chromosome, position, reference
#'   and alternate base, used when `df` is missing.
#' @param genome A [BSgenome::BSgenome] object whose chromosome names match
#'   `chr` (see [genome_string_to_bsgenome_object()]). The default needs
#'   the BSgenome.Hsapiens.1000genomes.hs37d5 package.
#' @param verbose Not used.
#' @return An ordered factor with the 96 SBS96 channels as levels (see
#'   [sbs96()]), one element per SNV.
#' @family mutation signatures and signature-based rescue
#' @template ai-note
#' @export
#' @examples
#' if (requireNamespace("BSgenome.Hsapiens.UCSC.hg38", quietly=TRUE)) {
#'     g <- BSgenome.Hsapiens.UCSC.hg38::BSgenome.Hsapiens.UCSC.hg38
#'     get_3mer(chr=c("chr22", "chr22"), pos=c(30000353, 30005238),
#'         refnt=c("G", "A"), altnt=c("T", "G"), genome=g)
#' }
get_3mer <- function(df, chr, pos, refnt, altnt,
    genome=BSgenome.Hsapiens.1000genomes.hs37d5::BSgenome.Hsapiens.1000genomes.hs37d5,
    verbose=FALSE)
{
    if (!missing(df)) {
        chr <- df$chr
        pos <- df$pos
        refnt <- df$refnt
        altnt <- df$altnt
    } else {
        if (missing(chr) || missing(pos) || missing(refnt) || missing(altnt))
            stop('must supply either "df" or all of chr, pos, refnt, alt')
    }
    
    muttype <- muttype.map[paste0(refnt, '>', altnt)]

    tmp <- Biostrings::getSeq(genome, GRanges(seqnames=chr,
                              ranges=IRanges(start=pos-1, end=pos+1)))

    ctx <- as.character(tmp)
    ctx.rc <- as.character(Biostrings::reverseComplement(tmp))
    type.and.ctx <- paste0(ifelse(refnt == 'C' | refnt == 'T', ctx, ctx.rc), ':', muttype)
    # sbs96 converts the string form into a factor to enforce ordering
    sbs96(type.and.ctx)
}


# Extremely simple heuristic for improving short-range phasing
# Ties caused by the abs() > abs() statement produce a bias in
# adjusted AFs.
# 10kb is probably much larger than the correlation signal
# caries, but it doesn't actually matter. 
#
# IMPORTANT: adjust_phase does NOT perform accurate long-range
# phasing. By setting the phase to the most agreeable VAF of
# the nearest hSNP, the phase for small ranges of VAFs near
# 0.5 will likely be incorrect; however, these small phase
# swaps are unlikely to affect the mutation models.
# The intention is to resolve regions with high imbalance and
# to thereby prevent AB "ping-ponging" between ABs near 0 and 1.
#
# N.B. with enough single cells, a method that harmonizes VAFs
# for multiple cells simultaneously would perform accurate long
# range phasing.
#
# 'pht' is a data.table that is modified by reference.

#' Correct short-range phase switches between neighboring germline SNPs
#'
#' An experimental heuristic, not used by the SCAN2 pipeline. Walking along
#' the heterozygous SNPs in order, it swaps the two haplotype counts of a
#' SNP whenever the swapped VAF is closer to the (possibly corrected) VAF of
#' the previous SNP within `dist.cutoff` bases. The aim is to stop the
#' allele balance from jumping between values near 0 and 1 in strongly
#' imbalanced regions.
#'
#' This is not accurate long-range phasing: in balanced regions (VAF near
#' 0.5) small phase errors are likely, but they should not affect the
#' mutation models. Ties are not swapped, which biases the adjusted VAFs a
#' little. Sites with a missing VAF (depth 0) are never swapped and break
#' the chain for the next site.
#'
#' @param pht A [data.table::data.table] of germline SNPs on one chromosome,
#'   sorted by position, with columns `pos`, `phased.hap1` and `phased.hap2`
#'   (read counts on each haplotype). Modified by reference.
#' @param dist.cutoff Only compare SNPs less than this many bases apart.
#' @param quiet If `FALSE`, print a warning that the method is experimental
#'   and the neighboring-SNP VAF correlation after adjustment. The
#'   correlation before adjustment is always printed.
#' @return Called for its side effect: `pht` gains a logical column
#'   `phase.adjusted` and has `phased.hap1` and `phased.hap2` swapped where it
#'   is `TRUE`. Returns `NULL` invisibly.
#' @family allele balance model: estimates at candidate sites
#' @keywords internal
#' @template ai-note
#' @export
#' @examples
#' pht <- data.table::data.table(pos=c(100, 600, 900, 50000),
#'     phased.hap1=c(9, 1, 8, 2), phased.hap2=c(1, 9, 2, 8))
#' adjust_phase(pht)
#' pht   # the SNP at 600 is swapped; the one at 50000 is too far away
adjust_phase <- function(pht, dist.cutoff=1e4, quiet=FALSE) {
    if (!quiet) cat("WARNING: adjust.phase is EXPERIMENTAL!\n")

    pos <- pht$pos
    dp <- pht$phased.hap1 + pht$phased.hap2
    # copy will be overwritten as the loop below runs
    af <- pht$phased.hap1 / dp
    cat(sprintf("adjust.phase: neighboring hSNP correlation before adjustment: %0.3f\n",
        cor(af[-1], af[-nrow(pht)], use='complete.obs')))

    # this can't be by independently evaluating each site. after evaluation of one
    # site, the next site's results may change.
    swapped <- logical(length(af))
    for (i in seq_along(af)[-1]) {
        swap.i <- pos[i] - pos[i-1] < dist.cutoff &&
                !is.na(af[i-1]) && !is.na(af[i]) &&
                abs(af[i-1]-af[i]) > abs(af[i-1]-(1-af[i]))
        swapped[i] <- swap.i
        if (swap.i)
            af[i] <- 1-af[i]
    }

    pht[, c('phased.hap1', 'phased.hap2', 'phase.adjusted') :=
        list(ifelse(swapped, phased.hap2, phased.hap1),
             ifelse(swapped, phased.hap1, phased.hap2),
             swapped)]

    if (!quiet) {
        cat(sprintf("adjust.phase: neighboring hSNP correlation after adjustment: %0.3f\n",
            cor(af[-1], af[-nrow(pht)], use='complete.obs')))
    }
}
