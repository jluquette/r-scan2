#' Read binned read counts with GC content
#'
#' Reads a table of read counts per genomic bin and joins it to the GC
#' content of each bin. The result is the input to the copy number and
#' amplification uniformity (MAPD) functions; [add_binned_counts()] calls it
#' for the single cell and the bulk.
#'
#' Both files are bgzipped, tabix-indexed tables read with
#' `read_tabix_data()`. They must use the same bins. The join keeps every
#' bin of the GC content file, so bins missing from the count file get a
#' count of `NA`.
#'
#' @param bin.path Path to the binned counts table, with columns `chr`,
#'   `start`, `end` and `count` (reads per bin).
#' @param gc.path Path to the GC content table, with columns `chr`, `start`,
#'   `end` and `GC` (fraction of G and C bases in the bin).
#' @return A [data.table::data.table] with columns `chr`, `start`, `end`,
#'   `count` and `GC`, one row per bin.
#' @family copy number (binned counts)
#' @template ai-note
#' @export
#' @examples
#' bc <- read_binned_counts(
#'     bin.path=system.file("extdata", "legacy_tiny_sc_binned_counts.tab.gz", package="scan2"),
#'     gc.path=system.file("extdata", "legacy_tiny_gc_content_bins.tab.gz", package="scan2"))
#' head(bc)
read_binned_counts <- function(bin.path, gc.path) {
    binned.counts <- read_tabix_data(path=bin.path,
        colClasses=list(character='chr', integer=c('start', 'end', 'count')))

    gc.content <- read_tabix_data(path=gc.path,
        colClasses=list(character='chr', integer=c('start', 'end'), numeric='GC'))
    
    binned.counts <- binned.counts[gc.content,,on=.(chr, start, end)]
    binned.counts
}


# Runs a very simple CNV-caller-like pipeline: GC-bias correction,
# segmentation with CBS and copy number assignment using a Ginkgo-like
# sum of squares minimization.
#
# If n.bins > 1, also collapse bins 

#' Copy number profile of a single cell
#'
#' Runs a simple copy number pipeline on the single cell's binned read
#' counts: optional merging of bins, GC bias correction, circular binary
#' segmentation and integer copy number assignment as in Ginkgo. It is a
#' diagnostic of amplification quality, not a CNV caller.
#'
#' The steps are [collapse_binned_counts()] (when `n.bins > 1`),
#' [gc_correct()], [segment_cbs()] with the Ginkgo (`"garvin"`) settings and
#' [mimic_ginkgo()]. Only autosomes and sex chromosomes are used. The
#' object is not modified.
#'
#' @param object A [SCAN2][SCAN2-class] object with binned counts (see
#'   [add_binned_counts()]).
#' @param n.bins Number of adjacent bins to merge into one before
#'   processing. 1 or less keeps the original bins.
#' @return Invisibly, a [data.table::data.table] with one row per (merged)
#'   bin: the columns of [read_binned_counts()] plus those added by
#'   [gc_correct()], [segment_cbs()] and [mimic_ginkgo()]; the integer copy
#'   number of each bin is `garvin.seg.integer`.
#' @family copy number (binned counts)
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' cn <- process_binned_counts(x, n.bins=10)
#' table(cn$garvin.seg.integer)
process_binned_counts <- function(object, n.bins=100) {
    primary.chroms <- c(genome_string_to_chroms(object@genome.string, group='auto'),
                        genome_string_to_chroms(object@genome.string, group='sex'))
    bc <- object@binned.counts$sc[chr %in% primary.chroms]
    if (n.bins > 1)
        bc <- collapse_binned_counts(bc, n.bins)

    bc <- gc_correct(bc)
    bc <- segment_cbs(bc, genome.string=object@genome.string, method='garvin')
    bc <- mimic_ginkgo(bc)
}


# Group bins into non-overlapping sets of `n.bins` each and sum them.

#' Merge adjacent bins of a binned count table
#'
#' Groups consecutive bins into non-overlapping sets of `n.bins` and sums
#' their read counts, giving a coarser binning. Used to compute copy number
#' and MAPD at larger bin sizes.
#'
#' Bins are grouped within each chromosome only, in table order; the last
#' group of a chromosome may have fewer than `n.bins` bins. The merged bin
#' spans from the first bin's start to the last bin's end, and its `GC` is
#' the mean GC of its bins. Other columns are dropped.
#'
#' @param binned.counts A [data.table::data.table] of binned counts with
#'   columns `chr`, `start`, `end`, `count` and `GC`, as from
#'   [read_binned_counts()], sorted by position within each chromosome.
#' @param n.bins Number of bins to merge into one.
#' @return A new [data.table::data.table] with columns `chr`, `start`,
#'   `end`, `count` and `GC`. The input is not modified.
#' @family copy number (binned counts)
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' nrow(x@binned.counts$sc)
#' bc10 <- collapse_binned_counts(x@binned.counts$sc, n.bins=10)
#' head(bc10)
collapse_binned_counts <- function(binned.counts, n.bins) {
    # Get original chromosome order
    chrs.in.order <- binned.counts[!duplicated(chr)]$chr

    # Only group within chromosomes
    ret <- rbindlist(lapply(chrs.in.order, function(this.chr) {
        bc <- binned.counts[chr == this.chr]
        # Generate more than needed, then keep the needed amount (head())
        split.id <- head(rep(1:ceiling(nrow(bc)/n.bins), each=n.bins), nrow(bc))
        bc[,.(chr=chr[1], start=start[1], end=tail(end,1), count=sum(count), GC=mean(GC)), #, hap1=sum(hap1, na.rm=T), hap2=sum(hap2, na.rm=T)),   # important to na.rm=T for hap1/2, because these are set to NA to avoid 0/0
            by=split.id]
    }))
    ret$split.id <- NULL
    ret
}


# binned.counts - data.table with counts of the numbers of reads
#   starting in each bin.  bins should be defined such that each
#   bin has an equal number of mappable bases and reads should be
#   filtered to match that definition of mappability (e.g., if
#   "mappable base" means "mappable with mapping quality 60", then reads
#   should be filtered to mapq>=60 as well.
# nuc.info - data.table with information about nucleotide content
#   in each bin.  Currently only G+C content is used.
# 
# N.B. GC correction is often performed on log-ratios, so we also
# use a log transform before calculating the residuals.

#' Correct binned read counts for GC bias
#'
#' Normalizes each bin's read count to the median bin and removes the trend
#' of read depth with GC content. The corrected ratios are the basis of copy
#' number segmentation and MAPD.
#'
#' Bins should hold equal numbers of mappable bases, and reads should be
#' filtered with the same mappability definition (e.g. mapping quality 60).
#' A pseudocount of 1 is added before computing `ratio`, the count relative
#' to the median bin. A lowess curve (`f=0.05`, much less smoothing than the
#' default, as in Baslan et al. 2012) of `log2(ratio)` against `GC` is the
#' expected log ratio; the corrected ratio is `ratio` divided by its
#' expected value.
#'
#' @param binned.counts A [data.table::data.table] of binned counts with
#'   columns `count` and `GC`, as from [read_binned_counts()]. It is
#'   modified by reference.
#' @return `binned.counts`, with the columns `ratio` (count relative to the
#'   median) and `ratio.gcnorm` (GC-corrected ratio) added by reference.
#' @family copy number (binned counts)
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' # copy() so that the object's own table is not modified
#' bc <- gc_correct(data.table::copy(x@binned.counts$sc))
#' head(bc)
gc_correct <- function(binned.counts) {
    # add a pseudocount to allow log() transforms
    binned.counts[, ratio := (count+1) / median(count+1)]
    # f=0.05 greatly decreases the default level of smoothing. taken from
    # Baslan et al.
    l <- lowess(binned.counts[['GC']], log2(binned.counts$ratio), f=0.05)
    expected.log.ratio <- approx(l$x, l$y, binned.counts[['GC']])$y
    binned.counts[, ratio.gcnorm := 2^(log2(ratio) - expected.log.ratio)]
    binned.counts
}


# MAPD is the median absolute pairwise difference, an indicator of amplification
# uniformity proposed by Affymetrix for aCGH data:
#
#   https://assets.thermofisher.com/TFS-Assets/LSG/brochures/mapd_snp6_whitepaper.pdf
#
#       MAPD = median(|log2(ratio_i) - log2(ratio_{i+1})|)
#
#   Low values = small differences in read depth between neighboring bins = good amplification
#   High values = big differences in read depth between neighboring bins = poor amplification
#
# where i denotes bin index i. There are many methods for computing and correcting
# the number of reads per bin and, eventually, the ratio relative to whatever
# a "normal" ratio is for a given single cell. We do not make any assumptions about
# that here.
#
# However, it is very important to point out that the log() transforms above imply
# that multiplying all bins by a constant c does not change MAPD.  I.e.,
#       log(c * r_i) - log(c * r_{i+1})
#           = log(c) + log(r_i) - log(c) - log(r_{i+1})
#           = log(r_i) - log(r_{i+1})
# This is particularly relevant since the final copy number ratios (`cn.ratio`)
# produced by the Baslan et al copy number profiling that is mimicked here (for
# diagnostic purposes, not CNV calling) are given by
#       lowratio / cn1,
# where lowratio is the mean normalized, GC-corrected read count per bin and
# cn1 is the required change in lowratio to declare a single-copy change.  In
# this code, `lowratio` is identical to `ratio.gcnorm` estimated by gc_correct().
# `cn1` is estimated in segment_cbs, but requires a fair amount of additional
# computation.  However, as argued above, `cn1` has no effect on MAPD, so we
# need not calculate cn1 for MAPD, which allows easy calculation of MAPD at many
# different bin sizes.

#' Median absolute pairwise difference (MAPD) of binned read depth
#'
#' MAPD measures how uniformly a single cell was amplified: the median
#' absolute difference in log2 read depth between neighboring bins. Low
#' values mean neighboring bins have similar depth (uniform amplification);
#' high values mean poor amplification. `compute_mapd()` computes it from a
#' vector of ratios; `compute_mapds()` computes it at a series of bin sizes.
#'
#' `MAPD = median(abs(log2(r[i]) - log2(r[i+1])))`
#'
#' where `r[i]` is the ratio of bin `i`. The measure was proposed by
#' Affymetrix for array CGH data. Because of the log transform, multiplying
#' all ratios by a constant does not change MAPD, so it can be computed from
#' GC-corrected ratios without copy number calling.
#'
#' `compute_mapds()` GC-corrects the bins with [gc_correct()], computes MAPD,
#' then repeatedly merges `nbins.cum` adjacent bins with
#' [collapse_binned_counts()] and recomputes it, until merged bins would hold
#' more than `nbins.max` original bins. Feeding each binning into the next
#' keeps this fast. [summary()] of a [SCAN2][SCAN2-class] object reports
#' these values, and also MAPD at 50 merged bins.
#'
#' @param ratios Numeric vector of read depth ratios of consecutive bins,
#'   e.g. the `ratio.gcnorm` column from [gc_correct()].
#' @param binned.counts A [data.table::data.table] of binned counts as from
#'   [read_binned_counts()]. N.B. the columns `ratio` and `ratio.gcnorm` are
#'   added to it by reference.
#' @param starting.width Size label of the original bins; the reported bin
#'   size is this times the number of merged bins.
#' @param nbins.cum Number of bins merged at each step.
#' @param nbins.max Largest number of original bins merged into one.
#' @return `compute_mapd()`: a single number. `compute_mapds()`: a
#'   data.frame with columns `binsize` and `mapd`, one row per bin size,
#'   starting with the original bins.
#' @family copy number (binned counts)
#' @template ai-note
#' @export
#' @examples
#' compute_mapd(c(1, 1.1, 0.9, 1.05, 2, 1.9))
#'
#' x <- example_scan2()
#' compute_mapds(data.table::copy(x@binned.counts$sc), nbins.max=16)
compute_mapd <- function(ratios) {
    median(abs(diff(log2(ratios))))
}


#nbins=c(1, 10, 50, 100, 500, 1000)) {
# Rather than let the user specify bins, make binsizes a sequence of powers
# so that each binning step can be fed into the next step to greatly reduce
# runtime.
#' @rdname compute_mapd
#' @export
compute_mapds <- function(binned.counts, starting.width=1000, nbins.cum=2, nbins.max=1024) {
    mapd1 <- compute_mapd(gc_correct(binned.counts)$ratio.gcnorm)
    ret.df <- data.frame(binsize=starting.width, mapd=mapd1)

    rebinned.counts <- copy(binned.counts)
    nbins <- cumprod(rep(nbins.cum,30))
    nbins <- nbins[nbins <= nbins.max]
    for (n in nbins) {
        rebinned.counts <- collapse_binned_counts(rebinned.counts, n.bins=nbins.cum)
        gc_correct(rebinned.counts)
        
        ret.df <- rbind(ret.df,
            data.frame(binsize=n*starting.width,
                mapd=compute_mapd(rebinned.counts$ratio.gcnorm))
        )
    }
    ret.df
}


# Implement the circular binary segmentation copy number calling approach
# used by both Baslan et al (2012) (an update of Navin et al 2011) and Ginkgo
# (Garvin et al 2015).  We do not recommend this segmentation for calling copy
# number mutations; rather, we employ it as a diagnostic tool to assess
# amplification quality.
#
# alpha, nperm, undo.SD, min.width are parameters to CBS. We provide presets
# corresponding to published pipelines:
#   baslan - Baslan et al 2012 Nat Protoc
#   baslan_mod - Modification of Baslan et al (by our lab) used in MAPD calculation
#            scripts. However, read the note on compute_mapd() as to why segmentation
#            does not affect MAPD values.
#   garvin - Garvin et al 2015 Nat Meth (Ginkgo)

#' Segment binned read depth with circular binary segmentation
#'
#' Splits each chromosome into segments of constant copy number with
#' [DNAcopy::segment()], using the settings of a published single cell
#' copy number pipeline. scan2 uses it as a diagnostic of amplification
#' quality, not to call copy number changes.
#'
#' The `log2(ratio.gcnorm)` values are smoothed with
#' [DNAcopy::smooth.CNA()] and segmented. Chromosomes are ordered as in the
#' genome (autosomes, then sex chromosomes). The random seed is fixed, so
#' results are reproducible. The presets are:
#'
#' | method | Source | alpha | nperm | undo.splits | min.width | seed |
#' |---|---|---|---|---|---|---|
#' | `baslan` | Baslan et al. 2012 Nat Protoc | 0.05 | 1000 | `sdundo`, 1 SD | 5 | 25 |
#' | `baslan_mod` | Baslan with a lower alpha, from the lab's MAPD scripts | 0.02 | 1000 | `sdundo`, 1 SD | 5 | 25 |
#' | `garvin` | Ginkgo, Garvin et al. 2015 Nat Methods | 0.01 | 10000 | `none` | 5 | 1 |
#'
#' The `garvin` values other than `min.width` are copies of the
#' DNAcopy defaults at the time, which may since have changed.
#'
#' @param binned.counts A [data.table::data.table] of binned counts with
#'   columns `chr`, `start` and `ratio.gcnorm` (see [gc_correct()]),
#'   sorted by genome position. It is modified by reference.
#' @param genome.string Genome string, `"hs37d5"`, `"hg38"` or `"mm10"`;
#'   sets the chromosome order.
#' @param method Preset of segmentation parameters, see Details.
#' @return `binned.counts`, with the columns `seg.id` (segment number) and
#'   `ratio.gcnorm.segmented` (the segment's mean ratio) added by reference.
#' @family copy number (binned counts)
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' bc <- gc_correct(collapse_binned_counts(x@binned.counts$sc, n.bins=10))
#' bc <- segment_cbs(bc, genome.string="hs37d5", method="garvin")
#' length(unique(bc$seg.id))
segment_cbs <- function(binned.counts, genome.string, method=c('baslan', 'baslan_mod', 'garvin')) {
    method <- match.arg(method)
    if (method == 'baslan') {
        seed <- 25
        alpha <- 0.05
        nperm <- 1000
        undo.splits <- 'sdundo'
        undo.SD <- 1
        min.width <- 5
    } else if (method == 'baslan_mod') {
        seed <- 25
        alpha <- 0.02
        nperm <- 1000
        undo.splits <- 'sdundo'
        undo.SD <- 1
        min.width <- 5
    } else if (method == 'garvin') {
        # Ginkgo used all defaults except binwidth=5. Others here are manually
        # copied defaults for DNAcopy::segment. Those interally defined defaults
        # may have changed since the Ginkgo publication. N.B., it IS the default
        # that undo.splits is not done.
        alpha <- 0.01
        nperm <- 10000
        undo.splits <- 'none'
        undo.SD <- 3
        min.width <- 5
        seed <- 1 # seed is not set in ginkgo/process.R, but we'd like reproducible results
    }

    # The circular binary segmentation algorithm sorts the table, so we
    # have to encode chromosomes as integers to ensure sorting is like
    #   chr1 < chr2 < chr3 < ...
    # and not
    #   chr1 < chr10 < chr11 < ... < chr2 < chr20 < ...
    chrom.order <- c(
        levels(seqnames(genome_string_to_tiling(genome.string, group='auto'))),
        levels(seqnames(genome_string_to_tiling(genome.string, group='sex')))
    )
    # Factors will be sorted correctly. No need to map to integers.
    chr.factor <- factor(binned.counts$chr, levels=chrom.order, ordered=TRUE)

    withr::local_seed(seed)
    co <- DNAcopy::CNA(log2(binned.counts$ratio.gcnorm),
        chr.factor, binned.counts$start, data.type='logratio', sampleid='dummy')
    sco <- DNAcopy::smooth.CNA(co) 
    segs <- DNAcopy::segment(sco, alpha=alpha, nperm=nperm, undo.splits=undo.splits,
        undo.SD=undo.SD, min.width=min.width, verbose=0)[[2]]

    # `segs` reduces binned.counts to one row per segment. Remap the
    # segment copy number values and a segment identifier back to the original bins.
    binned.counts[, seg.id := rep(seq_len(nrow(segs)), segs$num.mark)]
    # N.B.: method=garvin ignores the segment ratios (recomputes a similar value)
    binned.counts[, ratio.gcnorm.segmented := rep(2^segs$seg.mean, segs$num.mark)]
    binned.counts
}


# mimic how ginkgo would run on a single cell with no reference.

#' Integer copy numbers as Ginkgo assigns them
#'
#' Assigns an integer copy number to each segment the way Ginkgo does for a
#' single cell without a reference: it picks the genome-wide ploidy whose
#' scaled segment ratios are closest to whole numbers.
#'
#' Each segment's ratio is the median `ratio.gcnorm` of its bins, divided by
#' the mean of these over all bins so that the mean is 1. For each candidate
#' ploidy, the segment ratios are multiplied by it and the sum of squared
#' differences from the nearest integers is computed; the ploidy with the
#' smallest sum is used. This relies on copy numbers in a single cell being
#' integers.
#'
#' @param segmented.binned.counts A [data.table::data.table] from
#'   [segment_cbs()], with columns `seg.id` and `ratio.gcnorm`. It is
#'   modified by reference.
#' @param total.ploidies Candidate genome-wide ploidies.
#' @return Invisibly, `segmented.binned.counts` with columns added by
#'   reference: `garvin.seg` (normalized segment ratio),
#'   `garvin.seg.integer` (integer copy number) and
#'   `garvin.ratio.gcnorm.ploidy` (bin ratio times the chosen ploidy).
#' @family copy number (binned counts)
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' bc <- gc_correct(collapse_binned_counts(x@binned.counts$sc, n.bins=10))
#' bc <- segment_cbs(bc, genome.string="hs37d5", method="garvin")
#' mimic_ginkgo(bc)
#' table(bc$garvin.seg.integer)
mimic_ginkgo <- function(segmented.binned.counts, total.ploidies=seq(1.5,6,by=0.05)) {
    # Ginkgo: per-segment ratio is the median GC-corrected value for each segment. After
    # all medians are calculated, divide by the mean of those medians so that the mean
    # seg value is 1.
    segmented.binned.counts[, garvin.seg := median(ratio.gcnorm), by=seg.id][, garvin.seg := garvin.seg/mean(garvin.seg)]

    # Sum of squares (SoS) approach: in single cells, the ploidy of each region is an
    # integer value (in bulk, sub-clones with different ploidies at the same location
    # can exist; then, because those sub-clones cannot necessarily be deconvoluted, the
    # observed ploidy, which mixes the multiple integer ploidies at various levels, can
    # appear fractional).
    #
    # Because of this single cell property of integer ploidies in each region, can define
    # a *best* ratio -> ploidy mapping by minimizing the sum of squares error between
    # the integer copy numbers in each bin and the non-integer ratio*ploidy values.
    sos.errors <- setNames(sapply(total.ploidies, function(p) {
        local.ploidies <- segmented.binned.counts$garvin.seg*p
        sum((local.ploidies - round(local.ploidies))^2) 
    }), total.ploidies)

    ploidy <- as.numeric(names(sos.errors)[which.min(sos.errors)])
    # save the integer ploidies. maybe one day also return the SoS curves
    segmented.binned.counts[, garvin.seg.integer := round(garvin.seg*ploidy)]
    segmented.binned.counts[, garvin.ratio.gcnorm.ploidy := ratio.gcnorm*ploidy]
}
