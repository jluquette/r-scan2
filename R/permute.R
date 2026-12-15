#' Random genome positions within callable regions
#'
#' Draws `n.sample` random, distinct single-base positions inside the
#' callable regions with `bedtools shuffle`. These are the raw material for
#' mutation permutations.
#'
#' A dummy BED file of `n.sample` positions (plus 5%) is shuffled into the
#' `callable` regions with [bedtoolsr::bt.shuffle()] (`noOverlapping=TRUE`).
#' Positions below 50 are dropped, since BED is 0-based and position 0 would
#' fail sequence lookup; then the first `n.sample` are kept. Because the
#' dummy file is built on the first chromosome of `genome.file`, `n.sample`
#' cannot exceed that chromosome's length. Needs bedtools on the `PATH`.
#'
#' @param n.sample Number of positions to draw.
#' @param genome.file Path to a bedtools genome file: one chromosome and its
#'   length per line, tab-separated.
#' @param callable Path to a BED file of regions where positions may be
#'   placed.
#' @param seed Random seed for `bedtools shuffle`.
#' @return A data.frame with columns `chr` (character) and `pos`, with
#'   `n.sample` rows. An error if too few positions were generated, if
#'   `n.sample` is too large, or if positions are duplicated.
#' @family permutations
#' @template ai-note
#' @export
#' @examples
#' \dontrun{
#' # Needs bedtools and a bedtools genome file
#' bedtools_permute(n.sample=1000, genome.file="hs37d5.genome",
#'     callable="callable_regions.bed", seed=1)
#' }
bedtools_permute <- function(n.sample, genome.file, callable, seed) {
    g <- fread(genome.file)  # only read this to get a valid chromosome name

    real.n.sample <- n.sample
    n.sample <- n.sample*1.05 # add 5% to allow removal of positions < 50 bp
    if (n.sample > g[1,2][[1]])
        stop(paste('n.sample cannot exceed', g[1,2][[1]], 'due to current code limitations. '))

    # dummy data frame of single base positions to shuffle. the positions are ignored.
    tmpmuts <- cbind(rep(g[1,1][[1]], n.sample), 1:n.sample, 2:(n.sample+1))

    # Don't allow bt.shuffle to make its own file for tmpmuts. it does not make a threadsafe file name.
    tmpmuts.file <- tempfile(pattern='tmpmuts')
    utils::write.table(tmpmuts, file=tmpmuts.file, row.names=FALSE, col.names=FALSE, quote=FALSE, sep='\t')
    perms <- bedtoolsr::bt.shuffle(i=tmpmuts.file, g=genome.file, incl=callable, seed=seed, noOverlapping=TRUE)[,1:2]
    unlink(tmpmuts.file)

    colnames(perms) <- c('chr', 'pos')
    # beds are 0-indexed, getSeq is 1-indexed. this matters in the case where
    # the bed returns position 0, which will cause getSeq to throw an error.
    # maybe affects some other corner cases as well.
    perms <- perms[perms$pos >= 50,]
    perms$chr <- as.character(perms$chr)
    perms <- head(perms, real.n.sample)
    if (nrow(perms) < real.n.sample)
        stop(paste('failed to generate enough sites. requested', n.sample, 'got', nrow(perms)))

    if (anyDuplicated(paste(perms$chr, perms$pos)) > 0)
        stop('duplicate permutations found despite noOverlapping=TRUE')

    perms
}



#' Select random sites that match a mutation spectrum
#'
#' From a pool of random sites with assigned mutation channels, takes as
#' many complete permutation sets as possible, each with exactly the same
#' number of sites per channel as `spectrum.to.match`.
#'
#' The number of sets `k` is the smallest, over channels with mutations, of
#' the number of random sites in the channel divided by the number of
#' mutations in it. The pool is shuffled and, for each channel, the first
#' `k` times its count are taken, which is a random subset.
#'
#' @param spectrum.to.match Table of mutation counts per channel (e.g.
#'   `table(sbs96(muts$mutsig))`).
#' @param perms A data.frame of random sites with a column `mutsig`, an
#'   ordered factor with the same levels as `spectrum.to.match`, and `pos`.
#' @param quiet If `FALSE`, print the counts and limiting channels.
#' @return A list: `k`, the number of complete sets, and `perms`, a
#'   data.frame of `k` sets' worth of sites, grouped by channel (not yet split
#'   into sets). If not even one set can be made, `k=0` and `perms=NULL`.
#' @family permutations
#' @template ai-note
#' @export
#' @examples
#' spectrum <- table(sbs96(c("ACA:C>A", "ACA:C>A", "TCG:C>T")))
#' pool <- data.frame(chr="22", pos=1:30,
#'     mutsig=sbs96(rep(c("ACA:C>A", "TCG:C>T", "GCG:C>T"), each=10)))
#' set.seed(3)
#' sel <- select_perms(spectrum, pool, quiet=TRUE)
#' sel$k
#' table(droplevels(sel$perms$mutsig))
select_perms <- function(spectrum.to.match, perms, quiet=FALSE)
{
    # mutsig must be an ordered factor so that table() properly orders the
    # counts.
    real.muts <- spectrum.to.match
    perm.muts <- table(perms$mutsig)
    if (!quiet) {
        cat('real.muts ----- \n')
        print(real.muts)
        cat('perm.muts -------\n')
        print(perm.muts)
    }

    # how many permutation sets can we get from this sampling?
    limits <- floor(perm.muts/real.muts)

    if (!quiet) {
        print(cbind(real=real.muts, perm=perm.muts, ratio=limits))
        cat('top limiting factors\n')
        print(sort(limits))
    }

    k <- min(limits, na.rm=TRUE)  # NaNs can occur when there are 0 mutations of an entire class (e.g., T>A)
    if (k == 0) {
        return(list(k=0, perms=NULL))
    }
    # Don't give up here. Allow the caller to try with a bigger random sample.
    #if (k < 1)
        #stop("n.sample too low: unable to complete any permutations")
    
    if (anyNA(perms$mutsig)) {
        print(perms[is.na(perms$mutsig),])
        stop('got NA mutsigs in perms BEFORE sample')
    }

    # just randomly reorder (this isn't necessary, bt.shuffle is already unordered
    perms <- perms[sample(nrow(perms), size=nrow(perms), replace=FALSE),]

    if (anyNA(perms$pos)) {
        print(table(is.na(perms$pos)))
        stop('got NA positions in perms AFTER sample')
    }

    # select the first k of each type and ctx. since order is random, this is equivalent
    # to selecting a random subset of each SBS channel.
    list(k=k, perms=do.call(rbind, lapply(names(real.muts), function(mt) {
        n.real <- real.muts[mt]
        ret <- head(perms[perms$mutsig == mt,], k*n.real)
        # rownames take up an unbelievably large amount of memory and aren't useful
        rownames(ret) <- NULL
        if (anyNA(ret$pos)) {
            cat('k=', k, '\n')
            cat('n.real=', n.real, '\n')
            cat('mt=', mt, '\n')
            cat('nrow(perms)=', nrow(perms), '\n')
            cat('nrow(perms[perms$mutsig==mt,])=', nrow(perms[perms$mutsig==mt,]), '\n')
            stop('generated NA positions')
        }
        ret
    })))
}


################################################################################
# SNV PERMUTATION GENERATOR - uses SBS96 spectrum
################################################################################

#' Generate random SNV or indel sites with a given spectrum (removed)
#'
#' One round of permutation generation: draw many random sites in the
#' callable regions, turn them into random mutations, classify them and
#' keep as many sets matching the spectrum as possible. [make_perms()]
#' calls these repeatedly until it has enough sets.
#'
#' Both now stop with an error. Making random mutations needs the reference
#' sequence, and scan2 no longer depends on the BSgenome genome packages.
#' Permutation generation is to be rewritten outside scan2.
#'
#' @param muts A data.frame of the real mutations, with columns `refnt` and
#'   `altnt` (SNVs only).
#' @param spectrum Table of mutation counts per channel to match.
#' @param genome.file Path to a bedtools genome file.
#' @param callable Path to a BED file of callable regions.
#' @param seed Random seed for `bedtools shuffle`.
#' @param n.sample Number of random SNV sites to draw.
#' @param k Scale of the number of random indels drawn.
#' @param quiet If `FALSE`, print progress and memory use.
#' @return Does not return: always an error.
#' @family permutations
#' @template ai-note
#' @export
make_snv_perms_helper <- function(muts, spectrum, genome.file, callable, seed, n.sample=5e4, quiet=FALSE)
{
    stop("permutation generation was removed with scan2's reference genome (BSgenome) dependency; it is to be rewritten outside scan2")
}




################################################################################
# INDEL PERMUTATION GENERATOR - uses ID83 spectrum
################################################################################


#' @rdname make_snv_perms_helper
#' @export
make_indel_perms_helper <- function(spectrum, genome.file, callable, seed, k=1/50, quiet=FALSE)
{
    stop("permutation generation was removed with scan2's reference genome (BSgenome) dependency; it is to be rewritten outside scan2")
}
    


#' Make permutations of a set of mutations
#'
#' Generates `desired.perms` sets of random mutations in the callable
#' regions, each with exactly the same spectrum (SBS96 for SNVs, ID83 for
#' indels) as `muts`. Permutations are the null model for testing whether
#' mutations are enriched in genomic regions.
#'
#' Each round calls [make_snv_perms_helper()] or [make_indel_perms_helper()]
#' with a new seed, derived from `seed.base` and a random number (controlled
#' by future's seeding), and adds the sets it solved; rounds repeat until
#' enough sets exist (it may overshoot). Generating many random sites per
#' round avoids the constant overhead of `bedtools shuffle` (5-10 s per
#' call). If a round solves no set, the number of random sites is increased
#' (up to 10 times); after that it gives up. For example, n.sample=5e6 gave
#' 218 permutations of a cell with 1023 SNVs in one round (4 minutes). Peak
#' memory is about 4 GB for n.sample=1e7 or k=1/5.
#'
#' @param muts A data.frame of mutations of one type with columns `chr`,
#'   `pos`, `refnt`, `altnt`, `muttype` and `mutsig`.
#' @param genome.file Path to a bedtools genome file.
#' @param genome.string Genome string.
#' @param callable Path to a BED file of callable regions.
#' @param seed.base Sample-specific integer from which round seeds are made,
#'   so that different cells get different random sites.
#' @param muttype `"snv"` or `"indel"`.
#' @param n.sample Random SNV sites per round (see
#'   [make_snv_perms_helper()]); must be given even for indels.
#' @param k Indel generation scale (see [make_indel_perms_helper()]); must
#'   be given even for SNVs.
#' @param desired.perms Number of permutation sets wanted.
#' @param quiet If `FALSE`, print progress.
#' @param ... Passed to the helper.
#' @return A list: `total.solved` (number of sets made), `seed.base`,
#'   `seeds.used`, `muts` and `perms`, a list of `desired.perms` data.frames
#'   (columns `chr`, `pos`, `refnt`, `altnt`, `mutsig`). If `muts` has no
#'   rows, `perms` is a list of `NULL`s and `seeds.used` is `NA`. An error if
#'   `muts` has other mutation types or lacks a column.
#' @family permutations
#' @template ai-note
#' @export
#' @examples
#' \dontrun{
#' # Permutation generation was removed: this now stops with an error
#' snvs <- passing(example_scan2(), muttype="snv")
#' p <- make_perms(muts=snvs, genome.file="hs37d5.genome", genome.string="hs37d5",
#'     callable="callable_regions.bed", seed.base=1, muttype="snv",
#'     n.sample=1e6, k=1/50, desired.perms=100)
#' }
make_perms <- function(muts, genome.file, genome.string,
    callable, seed.base, muttype=c('snv','indel'),
    n.sample, k,   # {snv,indel}-generation-params. both must be specified though only one will be used
    desired.perms=1000, quiet=FALSE, ...)
{
    #   using n.samples=10 million, 6168 permutations of 1278-Oligo-5 (56 sSNVs)
    #   can be solved per call. (8 minute runtime)
    muttype <- match.arg(muttype)
    if (!all(muts$muttype == muttype))
        stop(paste0("all mutations in 'muts' must be of muttype=", muttype))

    reqcols <- c('chr', 'pos', 'refnt', 'altnt', 'muttype', 'mutsig')
    not.present <- !(reqcols %in% colnames(muts))
    if (any(not.present)) {
        stop(paste('required columns missing from parameter muts:', reqcols[not.present], collapse=' '))
    }

    if (!quiet) cat(paste('Making', muttype, 'permutations\n'))

    permuted.muts <- NULL
    i <- 1
    total.solved <- 0
    seeds.used <- c()

    # drop out early if there are no mutations
    if (nrow(muts) == 0) {
        return(list(total.solved=desired.perms,
            seed.base=seed.base,
            seeds.used=NA,
            muts=muts, #raw.perms=NULL,
            perms=lapply(1:desired.perms, function(i) NULL) # list of NULLs
        ))
    }

    random.generation.multiplier <- 1
    while (desired.perms - total.solved > 0) {
        # runif() will be controlled by future.apply
        # seed.base is intended to give a unique seeding to this sample so that
        # permuted sites across a batch of samples aren't the same.
        # extra arithmetic here just ensures we remain in 32-bit integer space
        this.seed <- as.integer((seed.base + as.integer(runif(n=1, min=0, max=1e8))) %% (2^31-1))
        if (!quiet) {
            cat('iteration', i, 'remaining to solve', desired.perms - total.solved, 'seed', this.seed, '\n')
        }
        if (muttype== 'indel') {
            ret <- make_indel_perms_helper(spectrum=table(id83(muts$mutsig)),
                genome.file=genome.file,
                callable=callable, seed=this.seed, quiet=quiet,
                k=random.generation.multiplier*k, ...)
        } else {
            ret <- make_snv_perms_helper(muts=muts, spectrum=table(sbs96(muts$mutsig)),
                genome.file=genome.file,
                callable=callable, seed=this.seed, quiet=quiet,
                n.sample=random.generation.multiplier*n.sample, ...)
        }
        i <- i+1
        seeds.used <- c(seeds.used, this.seed)
        total.solved <- total.solved + ret$k
        permuted.muts <- rbind(permuted.muts, ret$perms)
        # overshooting the requested perms is fine

        # the randomly generated sites could not solve a single permutation
        # (i.e., the mutation spectrum of all random sites contained < 1
        # copy of the input spectrum). try increasing the number of random
        # sites to compensate.
        if (ret$k == 0) {
            random.generation.multiplier <- random.generation.multiplier + 1
            if (random.generation.multiplier > 10) {
                stop(paste0('failed to solve a single permutation even with random.generation.multiplier = 10 - giving up. this error might be solvable by increasing --permtool-', muttype, '-generation-param'))
            }
            cat('iteration', i, 'solved 0 permutations. increasing number of randomly generated sites by a factor of', random.generation.multiplier, '\n')
        }
    }

    # chop up the mutations into individual permutation sets
    muttype.counts <- table(muts$mutsig)
    muts.by.muttype <- split(permuted.muts, permuted.muts$mutsig)
    all.muttypes <- names(muttype.counts)
    if (!quiet) {
        str(muts.by.muttype)
        print(all.muttypes)
        print(muttype.counts)
    }
    perms <- lapply(1:desired.perms, function(i) {
        ret <- do.call(rbind, lapply(all.muttypes, function(mt)
            muts.by.muttype[[mt]][(1 + (i-1)*muttype.counts[mt]):(i*muttype.counts[mt]),]))
        # Again ensure no rownames. Massive memory waste.
        rownames(ret) <- NULL
        ret
    })
    list(total.solved=total.solved, seed.base=seed.base, seeds.used=seeds.used, muts=muts, perms=perms) #, raw.perms=permuted.muts)
}


#' Concatenate permutations made in chunks
#'
#' Combines the results of several [make_perms()] calls for the same cell,
#' such as the parallel chunks of [make_permuted_mutations()], into one.
#' To combine permutations of different cells, use
#' [combine_permutations()].
#'
#' @param permlist A list of [make_perms()] results. All must have the same
#'   `seed.base` and the same number of input mutations.
#' @return A list like that of [make_perms()]: summed `total.solved`, all
#'   `seeds.used` and all `perms` concatenated, and `seed.base` and `muts`
#'   from the first element. An error if `seed.base` or the number of
#'   mutations differ.
#' @family permutations
#' @template ai-note
#' @export
#' @examples
#' p1 <- list(total.solved=2, seed.base=7, seeds.used=11, muts=data.frame(chr="22"),
#'     perms=list(data.frame(chr="22", pos=1L), data.frame(chr="22", pos=2L)))
#' p2 <- list(total.solved=1, seed.base=7, seeds.used=12, muts=data.frame(chr="22"),
#'     perms=list(data.frame(chr="22", pos=3L)))
#' p <- concat_perms(list(p1, p2))
#' p$total.solved
#' length(p$perms)
concat_perms <- function(permlist) {
    if (!all(sapply(permlist, function(p) p$seed.base == permlist[[1]]$seed.base)))
        stop('found differing seed.base values in permlist; were all permutations generated from the same single cell sample?')

    if (!all(sapply(permlist, function(p) nrow(p$muts) == nrow(permlist[[1]]$muts))))
        stop('found differing nrow(muts) in permlist; were all permutations generated from the same single cell sample?')

    list(
        total.solved=sum(sapply(permlist, function(p) p$total.solved)),
        seed.base=permlist[[1]]$seed.base,
        seeds.used=do.call(c, lapply(permlist, function(p) p$seeds.used)),
        muts=permlist[[1]]$muts,  # same across all perms
        #raw.perms=do.call(rbind, lapply(permlist, function(p) p$raw.perms)),
        perms=do.call(c, lapply(permlist, function(p) p$perms))
    )
}
