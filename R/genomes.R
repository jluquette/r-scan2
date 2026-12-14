#' Diploid autosomal genome size, in billions of base pairs
#'
#' The size of the genome that mutation burdens are extrapolated to: the
#' total length of the reference minus chrX, chrY and chrM, times two. It is
#' the default `gbp.per.genome` of [compute_mutburden()].
#'
#' The sizes are fixed constants from the UCSC genome size statistics: hg19
#' (93 contigs, used for hs37d5), hg38 (455 contigs, including alternate
#' haplotypes) and mm10 (66 contigs). Every contig other than X, Y and M
#' counts as autosomal, including unplaced and unlocalized ones.
#'
#' | Genome | Gbp |
#' |---|---|
#' | hs37d5 | 5.845001134 |
#' | hg38 | 5.992002452 |
#' | mm10 | 4.936158956 |
#'
#' @param object A [SCAN2][SCAN2-class] object. Only its genome is used.
#' @return The diploid size in billions of base pairs (Gbp). For an
#'   unsupported genome, -1 with three warnings: a burden computed from it is
#'   meaningless.
#' @family genomes and regions
#' @template ai-note
#' @export
#' @examples
#' x <- make_scan(config.path=system.file("extdata", "legacy_tiny_config.yaml", package="scan2"))
#' get_gbp_by_genome(x)
get_gbp_by_genome <- function(object) {
    if (object@genome.string == 'hs37d5') {
        # 93 contigs includes unplaced; see http://genomewiki.ucsc.edu/index.php/Hg19_Genome_size_statistics.
        total <- 3137161264
        chrx <- 155270560
        chry <- 59373566
        chrm <- 16571
        return((total - chrx - chry - chrm)*2 / 1e9) # = 5.845001134
    } else if (object@genome.string == 'hg38') {
        # 455 contigs; see http://genomewiki.ucsc.edu/index.php/Hg38_100-way_Genome_size_statistics
        total <- 3209286105
        chrx <- 156040895
        chry <- 57227415
        chrm <- 16569
        return((total - chrx - chry - chrm)*2 / 1e9) # = 5.992002452
    } else if (object@genome.string == 'mm10') {
        # 66 contigs; see http://genomewiki.ucsc.edu/index.php/Hg38_100-way_Genome_size_statistics
        total <- 2730871774
        chrx <- 171031299
        chry <- 91744698
        chrm <- 16299
        return((total - chrx - chry - chrm)*2 / 1e9) # = 4.936158956
    } else {
        warning(paste('gbp not yet implemented for genome', object@genome.string))
        warning("the mutation burden for this analysis is a placeholder!")
        warning("DO NOT USE!")
        # hopefully returning a negative number will alert people that something
        # has gone wrong so they don't ignore the warning messages above
        return(-1)
    }
}


# N.B.: GenomeInfoDb::Seqinfo(genome="*") is a special way to call the Seqinfo()
# constructor that queries NCBI or UCSC for the seqinfo data. Querying an
# external server leads to some problems:
#       1. call fail due to lack of internet connectivity on compute nodes or
#       2. a call fail if too many jobs are run in parallel (NCBI or UCSC may
#          reject too many concurrent connections).
#
# An unsolved issue is that
# the NCBI and UCSC servers do not coordinate with Bioconductor
# BSgenome package maintainers when updating their objects. This can
# lead to mismatches between the internet-fetched Seqinfo() and the
# data in the BSgenome package.
#
# This isn't easy to solve: we now distribute our own copies of Seqinfo
# objects with the scan2 package, so an external server is no longer
# queried. However, new installations of SCAN2 will likely use newer
# bioconductor packages, leading to mismatches between our distributed
# Seqinfo objects and the BSgenome packages.

#' Sequence information for a supported genome
#'
#' Returns the chromosome names, lengths and circularity for a genome, from a
#' copy distributed with scan2, so that no internet connection is needed.
#'
#' The copies were fetched with `GenomeInfoDb::Seqinfo(genome=...)` using the
#' assembly names GRCh37.p13 (for hs37d5), hg38 and mm10. They can differ
#' slightly from the Seqinfo of a newer BSgenome package, because NCBI and
#' UCSC do not update their records in step with Bioconductor.
#'
#' @param genome Genome string: one of `"hs37d5"`, `"hg38"` or `"mm10"`.
#' @param update If `TRUE`, fetch the Seqinfo again from NCBI or UCSC and
#'   overwrite the copy in the installed scan2 package. Needs internet access
#'   and write access to the package's installation directory. This is
#'   intended: it lets an installation pick up current Seqinfo when another
#'   Bioconductor package has been updated and no longer matches the copy
#'   shipped with scan2.
#' @return A [GenomeInfoDb::Seqinfo] object.
#' @family genomes and regions
#' @template ai-note
#' @export
#' @examples
#' sqi <- genome_string_to_seqinfo_object("hs37d5")
#' sqi[c("1", "22", "X")]
genome_string_to_seqinfo_object <- function(genome=c('hs37d5', 'hg38', 'mm10'), update=FALSE) {
    genome <- match.arg(genome)

    update_or_return <- function(file.tag) {
        f <- system.file('extdata', paste0(genome, '___', file.tag, '.rda'), package='scan2')
        if (update) {
            cat(paste0('Updating internal SCAN2 Seqinfo object for genome ', genome, ' (=', file.tag, ')\n'))
            cat("Fetching from UCSC or NCBI servers..\n")
            seqinfo <- GenomeInfoDb::Seqinfo(genome=file.tag)
            save(seqinfo, file=f, compress=FALSE)
        } else {
            seqinfo <- get(load(f))
        }
        return(seqinfo)
    }

    if (genome == 'hs37d5') {
        return(update_or_return('GRCh37.p13'))
    } else if (genome == 'hg38') {
        return(update_or_return('hg38'))
    } else if (genome == 'mm10') {
        return(update_or_return('mm10'))
    } else {
        # shouldn't be possible
        stop("unsupported genome string")
    }
}


# Avoid this function when possible.  Attaching the BSgenome packages consumes a
# large amount of memory and, due to using the futures package (which forks the
# main R process) for our parallelization, that memory usage is multiplied by
# the number of parallel cores used.

#' BSgenome object for a supported genome
#'
#' Loads the BSgenome package for a genome and returns its genome object, for
#' reading reference sequence.
#'
#' The BSgenome packages are large, so they are suggested rather than
#' required dependencies: install the one for your genome with
#' `BiocManager::install()`. Loading one takes a lot of memory, and with
#' forked parallel workers that memory is used once per worker, so scan2
#' uses [genome_string_to_seqinfo_object()] where sequence is not needed.
#'
#' @inheritParams genome_string_to_seqinfo_object
#' @return A [BSgenome::BSgenome] object from the package:
#'
#'   | Genome | Package |
#'   |---|---|
#'   | hs37d5 | BSgenome.Hsapiens.1000genomes.hs37d5 |
#'   | hg38 | BSgenome.Hsapiens.UCSC.hg38 |
#'   | mm10 | BSgenome.Mmusculus.UCSC.mm10 |
#'
#'   An error naming the package if it is not installed.
#' @family genomes and regions
#' @template ai-note
#' @export
#' @examples
#' if (requireNamespace("BSgenome.Hsapiens.1000genomes.hs37d5", quietly=TRUE)) {
#'     g <- genome_string_to_bsgenome_object("hs37d5")
#'     Biostrings::getSeq(g, "22", start=30000000, end=30000020)
#' }
genome_string_to_bsgenome_object <- function(genome=c('hs37d5', 'hg38', 'mm10')) {
    genome <- match.arg(genome)

    # BSgenome packages are large and each is only needed for one genome, so
    # they are Suggests: load the one requested and get its genome object.
    pkg <- c(hs37d5='BSgenome.Hsapiens.1000genomes.hs37d5',
             hg38='BSgenome.Hsapiens.UCSC.hg38',
             mm10='BSgenome.Mmusculus.UCSC.mm10')[genome]
    if (!is.na(pkg)) {
        if (!requireNamespace(pkg, quietly=TRUE))
            stop(sprintf("genome '%s' requires the Bioconductor package %s", genome, pkg))
        genome <- getExportedValue(pkg, pkg)
    } else {
        # shouldn't be possible
        stop('unsupported genome string')
    }
    genome
}


#' Chromosome names of a genome, by group
#'
#' Returns the names of the autosomes, sex chromosomes or circular
#' chromosomes of a genome, in the genome's own naming style (`"22"` for
#' hs37d5, `"chr22"` for hg38 and mm10).
#'
#' @param genome Genome string: one of `"hs37d5"`, `"hg38"` or `"mm10"`.
#' @param sqi The genome's Seqinfo, used only to determine the naming style.
#' @param group Which chromosomes: `"auto"` (autosomes), `"sex"` (X and Y),
#'   `"circular"` (the mitochondrial genome) or `"all"`.
#' @return A character vector of chromosome names, from
#'   [GenomeInfoDb::extractSeqlevelsByGroup()].
#' @family genomes and regions
#' @template ai-note
#' @export
#' @examples
#' genome_string_to_chroms("hs37d5", group="sex")
#' genome_string_to_chroms("hg38", group="auto")
genome_string_to_chroms <- function(genome,
    sqi=genome_string_to_seqinfo_object(genome),
    group=c('auto', 'sex', 'circular', 'all'))
{
    group <- match.arg(group)

    if (genome == 'hs37d5') {
        species <- 'Homo_sapiens'
    } else if (genome == 'hg38') {
        species <- 'Homo_sapiens'
    } else if (genome == 'mm10') {
        species <- 'Mus_musculus'
    } else {
        # shouldn't be possible
        stop("unsupported genome string")
    }

    # seqlevelsStyle()[1] - 'hs37d5' returns both NCBI and Ensembl as styles, pick the first one
    GenomeInfoDb::extractSeqlevelsByGroup(species=species, style=seqlevelsStyle(sqi)[1], group=group)
}


#' Chromosome sets of a SCAN2 analysis
#'
#' `get_autosomes()` and `get_sex_chroms()` return the autosomes and sex
#' chromosomes that the analysis covers: those of the genome that appear in
#' the object's analysis regions. `haploid_chroms()` returns the chromosomes
#' that are haploid in the sample: X and Y for a male, none for a female.
#'
#' `haploid_chroms()` depends only on the genome and the sample's sex, not on
#' the analysis regions.
#'
#' @param object A [SCAN2][SCAN2-class] object.
#' @return A character vector of chromosome names. `get_autosomes()` and
#'   `get_sex_chroms()` return `character(0)` when the analysis covers none;
#'   `haploid_chroms()` returns `NULL` for a female.
#' @family genomes and regions
#' @template ai-note
#' @export
#' @examples
#' x <- make_scan(config.path=system.file("extdata", "legacy_tiny_config.yaml", package="scan2"))
#' get_autosomes(x)    # the tiny test set covers part of chromosome 22
#' get_sex_chroms(x)
#' haploid_chroms(x)   # a female sample
haploid_chroms <- function(object) {
    haploid.chroms <- c()
    if (object@genome.string == 'hs37d5' || object@genome.string == 'hg38') {
        if (object@sex == 'male')
            haploid.chroms <- genome_string_to_chroms(object@genome.string, group='sex')
    } else if (object@genome.string == 'mm10') {
        if (object@sex == 'male')
            haploid.chroms <- genome_string_to_chroms(object@genome.string, group='sex')
    } else {
        stop(paste('unsupported genome string', object@genome.string))
    }
    return(haploid.chroms)
}

#' @rdname haploid_chroms
#' @export
get_autosomes <- function(object) {
    autosome.names <- genome_string_to_chroms(object@genome.string, group='auto')
    autosome.names <- autosome.names[autosome.names %in% as.character(seqnames(object@analysis.regions))]
    autosome.names
}

#' @rdname haploid_chroms
#' @export
get_sex_chroms <- function(object) {
    sex.chrom.names <- genome_string_to_chroms(object@genome.string, group='sex')
    sex.chrom.names <- sex.chrom.names[sex.chrom.names %in% as.character(seqnames(object@analysis.regions))]
    sex.chrom.names
}

######################################################################################
# Genome tiling functions
#
# These tiling functions work reasonably well for analysis sets that are mostly
# contiguous, even when those sets are small, such as those used in demo runs.
# They likely do not work well for highly non-contiguous sets like exomes.
######################################################################################

#' Tile a whole genome into fixed-width windows
#'
#' Splits the chromosomes of one group (autosomes, sex chromosomes, ...) into
#' windows of `tilewidth` base pairs. The last window of each chromosome is
#' shorter, ending at the chromosome's end.
#'
#' @inheritParams genome_string_to_chroms
#' @param tilewidth Window width in base pairs.
#' @return A [GenomicRanges::GRanges] of windows, with the genome's Seqinfo
#'   restricted to the tiled chromosomes.
#' @seealso [analysis_set_tiling()] to tile only the analyzed regions.
#' @family genomes and regions
#' @template ai-note
#' @export
#' @examples
#' genome_string_to_tiling("hs37d5", tilewidth=50e6, group="sex")
genome_string_to_tiling <- function(genome=c('hs37d5', 'hg38', 'mm10'), tilewidth=10e6, group=c('auto', 'sex', 'circular', 'all')) {
    genome <- match.arg(genome)
    group <- match.arg(group)

    sqi <- genome_string_to_seqinfo_object(genome=genome)
    chroms.to.tile <- genome_string_to_chroms(genome=genome, sqi=sqi, group=group)
    grs <- GenomicRanges::tileGenome(seqlengths=sqi[chroms.to.tile], tilewidth=tilewidth, cut.last.tile.in.chrom=TRUE)
    grs
}


# Tile the analysis set with `tilewidth` windows.  The "analysis set" is `object@analysis.regions`
# If you have a config.yaml file but no object, just build a dummy SCAN2 object with
#   make_scan(config=config.yaml)

#' Tile the analyzed regions into fixed-width windows
#'
#' Splits the regions a SCAN2 analysis covers into windows of `tilewidth`
#' base pairs, for processing in chunks. `analysis_set_tiling()` tiles the
#' object's analysis regions; `analysis_set_tiling_helper()` tiles any
#' [GenomicRanges::GRanges].
#'
#' Each region is split into equal-width windows of at most `tilewidth`
#' bases (see [GenomicRanges::tile()]). Windows never cross region
#' boundaries. This works well for analysis sets that are mostly contiguous,
#' even small ones like the demo data, but likely not for highly fragmented
#' sets such as exomes.
#'
#' @param object A [SCAN2][SCAN2-class] object.
#' @param regions A [GenomicRanges::GRanges] of regions to tile.
#' @param tilewidth Maximum window width in base pairs.
#' @param quiet If `FALSE`, print the total size, the number of windows and
#'   the coordinates of every window.
#' @return A [GenomicRanges::GRanges] of windows, with the Seqinfo of the
#'   input regions.
#' @seealso [analysis_set_tiling_for_parallelization()] to choose the window
#'   width from the number of cores; [genome_string_to_tiling()] to tile a
#'   whole genome.
#' @family genomes and regions
#' @template ai-note
#' @export
#' @examples
#' x <- make_scan(config.path=system.file("extdata", "legacy_tiny_config.yaml", package="scan2"))
#' analysis_set_tiling(x, tilewidth=500e3)
analysis_set_tiling <- function(object, tilewidth=10e6, quiet=FALSE) {
    analysis_set_tiling_helper(regions=object@analysis.regions, tilewidth=tilewidth, quiet=quiet)
}


#' @rdname analysis_set_tiling
#' @export
analysis_set_tiling_helper <- function(regions, tilewidth=10e6, quiet=FALSE) {
    # GenomicRanges::tile() does not preserve seqinfo() of the input GRanges.
    # Seems like unintended behavior.
    grs <- unlist(GenomicRanges::tile(regions, width=tilewidth)) 
    seqinfo(grs) <- GenomeInfoDb::seqinfo(regions)

    if (!quiet) {
        cat(sprintf("Analysis set: %.1f megabases over %d tiles; target tilewidth=%d.\n",
            sum(width(grs))/1e6, length(grs), tilewidth))
        cat('Detailed chunk schedule:\n')
        cat(sprintf('%7s %5s %10s %10s\n', 'Chunk', 'Chr', 'Start', 'End'))
        for (i in seq_along(grs)) {
            cat(sprintf('%7d %5s %10d %10d\n', i,
                as.character(seqnames(grs)[i]), start(grs)[i], end(grs)[i]))
        }
    }
    grs
}


# Wrapper for analysis_set_tiling() meant to select a tilewidth that will
# make decent (i.e., hopefully close to equal) use of the supplied cores.
#
# Split work into `total.tiles` = n.cores * tiles.per.core, except when this
# would create tiles too far below `min.tile.width`.  Badness of the tile set
# should take into account:
#   1. Not using all available cores. E.g., analyzing a 1Mb region with 16
#      cores would result in 6 unused cores if min.tile.width=100kb were
#      strictly enforced. So, try to make total.tiles a multiple of n.cores
#      if possible.
#   2. If possible, it's good to have many jobs per core to enable progress
#      bar printing. E.g., if the work is split into exactly 1 job per core,
#      then no updates would be given until the entire pipeline finishes.
#   3. the reasons listed below about why excessively tiny tiles might lead
#      to reduced performance.
#
# There are a couple of reasons for wanting to enforce a min.tile.width:
#   1. Overhead of future_lapply may dominate the actual computation
#   2. Some parts of the SCAN2 pipeline require reading a large region than
#      the analyzed area - for example, in AB estimation flanking regions
#      of 10kb, 100kb or 1Mb are added to obtain heterozygous germline
#      variants near the edges of each window.

#' Tile the analyzed regions for parallel processing
#'
#' Chooses a window width that splits the analyzed regions into about
#' `total.tiles` windows, a multiple of the number of cores, then tiles them
#' with [analysis_set_tiling()]. `analysis_set_tiling_for_parallelization()`
#' uses the object's analysis regions; the `_helper()` form takes any
#' [GenomicRanges::GRanges].
#'
#' The number of windows per core is chosen so that the total is as close as
#' possible to `total.tiles` while each window stays at least
#' `min.tile.width` bases wide. Many windows per core keeps all cores busy
#' to the end and lets progress be reported; a minimum width keeps the
#' per-window overhead small, and matters because some steps read flanking
#' sequence around each window. If no number of windows per core satisfies
#' `min.tile.width`, one window per core is used. `total.tiles` is raised to
#' at least the number of chromosomes, since a window never spans two.
#'
#' @inheritParams analysis_set_tiling
#' @param total.tiles Target total number of windows.
#' @param min.tile.width Minimum window width in base pairs.
#' @param n.cores Number of cores the windows will be shared among. Defaults
#'   to the number of workers in the current [future::plan()].
#' @param quiet If `FALSE`, print the window schedule (as
#'   [analysis_set_tiling()] does), the windows per core and a summary of the
#'   window widths.
#' @return A [GenomicRanges::GRanges] of windows, as from
#'   [analysis_set_tiling()].
#' @family genomes and regions
#' @template ai-note
#' @export
#' @examples
#' x <- make_scan(config.path=system.file("extdata", "legacy_tiny_config.yaml", package="scan2"))
#' tiles <- analysis_set_tiling_for_parallelization(x, n.cores=2, quiet=TRUE)
#' length(tiles)   # 2 Mb as 20 windows of 100 kb, 10 per core
analysis_set_tiling_for_parallelization <- function(object, total.tiles=300, min.tile.width=1e5, n.cores=future::nbrOfWorkers(), quiet=FALSE)
{
    analysis_set_tiling_for_parallelization_helper(regions=object@analysis.regions,
        total.tiles=total.tiles,
        min.tile.width=min.tile.width,
        n.cores=n.cores,
        quiet=quiet)
}


#' @rdname analysis_set_tiling_for_parallelization
#' @export
analysis_set_tiling_for_parallelization_helper <- function(regions, total.tiles=300, min.tile.width=1e5, n.cores=future::nbrOfWorkers(), quiet=FALSE)
{
    total.bp <- sum(width(regions))

    # Tiles are never larger than one chromosome, so enforce #chroms
    # as the tile minimum.
    total.tiles <- max(total.tiles, length(unique(seqnames(reduce(regions)))))

    possible.tiles.per.core <- (1:total.tiles)
    bp.per.tile <- as.integer(ceiling(total.bp/(possible.tiles.per.core*n.cores)))
    possible.tiles.per.core <- possible.tiles.per.core[bp.per.tile >= min.tile.width]
    if (length(possible.tiles.per.core) == 0) {
        # If there are no tile sets that satisfy the min.tile.width, then
        # just use 1 tile per core (= maximize tile size).
        tiles.per.core <- 1
    } else {
        # Otherwise, choose tiles per core to get closest to `total.tiles` jobs.
        tiles.per.core <- possible.tiles.per.core[which.min(abs(possible.tiles.per.core*n.cores - total.tiles))]
    }

    n.tiles <- n.cores*tiles.per.core
    tilewidth <- as.integer(ceiling(total.bp/n.tiles))

    grs <- analysis_set_tiling_helper(regions=regions, tilewidth=tilewidth, quiet=quiet)
    if (!quiet) {
        cat('Parallelizing with', n.cores, 'cores,', tiles.per.core, 'target tiles per core,', length(grs), 'actual tiles.\n')
        cat('Tile size summary (in Mb):\n')
        print(summary(width(grs)/1e6))
    }
    grs
}
