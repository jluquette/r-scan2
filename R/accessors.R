# Stops unless x is a non-empty list whose elements are all SCAN2 objects or
# all summary.SCAN2 objects (subclasses included). Used by the list methods.
check_scan2_list <- function(x) {
    all_are <- function(cls) all(vapply(x, methods::is, logical(1), class2=cls))
    if (length(x) == 0 || !(all_are('SCAN2') || all_are('summary.SCAN2')))
        stop('x must be a non-empty list of SCAN2 or summary.SCAN2 objects', call.=FALSE)
    invisible(x)
}

#' Sample names, amplification, bulk and sex of SCAN2 objects
#'
#' Read the basic sample metadata stored in a SCAN2 object: the single cell
#' ID, the whole-genome amplification protocol, the matched bulk ID and the
#' sex. Use them to label results or to split a list of cells into groups.
#'
#' Each function has a method for [SCAN2][SCAN2-class] objects, for
#' [summary.SCAN2][summary.SCAN2-class] objects and for a list of either. The
#' list methods apply the function to every element and simplify the result
#' with [base::sapply()]. A list that is empty or mixes `SCAN2` and
#' `summary.SCAN2` objects is an error.
#'
#' The values are set from the configuration when the object is made by
#' [make_scan()].
#'
#' @param x A [SCAN2][SCAN2-class] object, a
#'   [summary.SCAN2][summary.SCAN2-class] object, or a non-empty list whose
#'   elements are all `SCAN2` or all `summary.SCAN2` objects.
#' @return
#' * `name()`: the single cell ID, a character string. For a list, a
#'   character vector with one ID per element.
#' * `amp()`: the amplification protocol (for example `"MDA"` or `"PTA"`),
#'   named by the single cell ID.
#' * `bulk()`: the bulk sample ID, named by the single cell ID.
#' * `sex()`: the sample's sex (`"male"` or `"female"`), which decides whether X and Y are treated as haploid (see [haploid_chroms()]), named by
#'   the single cell ID.
#'
#' For a list, `amp()`, `bulk()` and `sex()` return a named character vector
#' with one element per object.
#' @family scan2 object data access
#' @template ai-note
#' @export
#' @examples
#' s <- example_scan2(summary=TRUE)
#' name(s)
#' amp(s)
#' bulk(s)
#' sex(s)
#'
#' # A list of objects gives one value per object
#' sex(list(s, s))
setGeneric("name", function(x) standardGeneric("name"))
#' @rdname name
setMethod("name", "SCAN2", function(x) {
    x@single.cell
})

#' @rdname name
setMethod("name", "summary.SCAN2", function(x) {
    x@single.cell
})

#' @rdname name
setMethod("name", "list", function(x) {
    check_scan2_list(x)
    sapply(x, name)
})



#' @rdname name
#' @export
setGeneric("amp", function(x) standardGeneric("amp"))
#' @rdname name
setMethod("amp", "SCAN2", function(x) {
    setNames(x@amplification, name(x))
})

#' @rdname name
setMethod("amp", "summary.SCAN2", function(x) {
    setNames(x@amplification, name(x))
})

#' @rdname name
setMethod("amp", "list", function(x) {
    check_scan2_list(x)
    sapply(x, amp)
})



#' @rdname name
#' @export
setGeneric("bulk", function(x) standardGeneric("bulk"))
#' @rdname name
setMethod("bulk", "SCAN2", function(x) {
    setNames(x@bulk, name(x))
})

#' @rdname name
setMethod("bulk", "summary.SCAN2", function(x) {
    setNames(x@bulk, name(x))
})

#' @rdname name
setMethod("bulk", "list", function(x) {
    check_scan2_list(x)
    sapply(x, bulk)
})



#' @rdname name
#' @export
setGeneric("sex", function(x) standardGeneric("sex"))
#' @rdname name
setMethod("sex", "SCAN2", function(x) {
    setNames(x@sex, name(x))
})

#' @rdname name
setMethod("sex", "summary.SCAN2", function(x) {
    setNames(x@sex, name(x))
})

#' @rdname name
setMethod("sex", "list", function(x) {
    check_scan2_list(x)
    sapply(x, sex)
})



#' Configuration used to make a SCAN2 object
#'
#' Returns the configuration that the SCAN2 pipeline run used for this cell:
#' sample names, BAM paths, genome, analysis regions and calling parameters.
#' Use it to check how a result was produced.
#'
#' The configuration is the parsed YAML file given to [make_scan()], stored
#' unchanged in the object. A [summary.SCAN2][summary.SCAN2-class] object
#' keeps the same list.
#'
#' @param x A [SCAN2][SCAN2-class] object, a
#'   [summary.SCAN2][summary.SCAN2-class] object, or a non-empty list whose
#'   elements are all `SCAN2` or all `summary.SCAN2` objects.
#' @return A named list of configuration values. For a list of objects, a
#'   list of such lists named by single cell ID.
#' @family scan2 object data access
#' @template ai-note
#' @export
#' @examples
#' s <- example_scan2(summary=TRUE)
#' cfg <- config(s)
#' cfg$genome
#' cfg$analysis_regions
setGeneric("config", function(x) standardGeneric("config"))
#' @rdname config
setMethod("config", "SCAN2", function(x) {
    x@config
})

#' @rdname config
setMethod("config", "summary.SCAN2", function(x) {
    x@config
})

#' @rdname config
setMethod("config", "list", function(x) {
    check_scan2_list(x)
    setNames(lapply(x, config), name(x))
})



#' Package and pipeline versions that made a SCAN2 object
#'
#' Returns the version of the scan2 R package and of the SCAN2 pipeline that
#' made an object, so you can tell which software produced a result.
#'
#' When scan2 is attached, this generic masks the `version` object of base R
#' (the same as [R.version]); use `base::version` or `R.version` for that.
#'
#' @param x A [SCAN2][SCAN2-class] object, a
#'   [summary.SCAN2][summary.SCAN2-class] object, or a non-empty list whose
#'   elements are all `SCAN2` or all `summary.SCAN2` objects.
#' @return A list with elements `package.version` (character) and
#'   `pipeline.version` (a character vector with elements `version`,
#'   `buildnum` and `githash`; `NA` when the object was not made by the
#'   pipeline). For a list of objects, a list of such lists named by single
#'   cell ID.
#' @family scan2 object data access
#' @template ai-note
#' @export
#' @examples
#' s <- example_scan2(summary=TRUE)
#' version(s)
setGeneric("version", function(x) standardGeneric("version"))
#' @rdname version
setMethod("version", "SCAN2", function(x) {
    list(package.version=x@package.version, pipeline.version=x@pipeline.version)
})

#' @rdname version
setMethod("version", "summary.SCAN2", function(x) {
    list(package.version=x@package.version, pipeline.version=x@pipeline.version)
})

#' @rdname version
setMethod("version", "list", function(x) {
    check_scan2_list(x)
    setNames(lapply(x, version), name(x))
})


#' Target false discovery rate used to call mutations
#'
#' Returns the target FDR at which VAF-based somatic mutations were called
#' for a cell. Calls from [passing()] and the burden from [mutburden()] are
#' for this FDR.
#'
#' For a [SCAN2][SCAN2-class] object this is the `target.fdr` given to
#' [call_mutations()]. For a [summary.SCAN2][summary.SCAN2-class] object it
#' is the target FDR selected when the summary was made.
#'
#' @param x A [SCAN2][SCAN2-class] object, a
#'   [summary.SCAN2][summary.SCAN2-class] object, or a non-empty list whose
#'   elements are all `SCAN2` or all `summary.SCAN2` objects.
#' @return A number between 0 and 1. `NULL` for a `SCAN2` object whose
#'   mutations have not been called. For a list, a numeric vector named by
#'   single cell ID.
#' @family scan2 object data access
#' @template ai-note
#' @export
#' @examples
#' s <- example_scan2(summary=TRUE)
#' target_fdr(s)
#' target_fdr(list(s, s))
setGeneric("target_fdr", function(x) standardGeneric("target_fdr"))
#' @rdname target_fdr
setMethod("target_fdr", "SCAN2", function(x) {
    x@call.mutations$target.fdr
})

#' @rdname target_fdr
setMethod("target_fdr", "summary.SCAN2", function(x) {
    x@call.mutations.and.mutburden$selected.target.fdr
})

#' @rdname target_fdr
setMethod("target_fdr", "list", function(x) {
    check_scan2_list(x)
    setNames(sapply(x, target_fdr), name(x))
})


#' Joint depth table of the single cell and bulk
#'
#' Returns the number of genome positions at each combination of single cell
#' read depth and bulk read depth. This is the depth profile from which
#' analyzable base pairs ([analyzable_basepairs()]), the single cell depth
#' distribution ([dp_distn()]) and mean coverage are computed.
#'
#' Rows are single cell depth and columns are bulk depth, both starting at 0;
#' so `dptab(x)[i, j]` counts positions with single cell depth `i-1` and bulk
#' depth `j-1`. Depths above the maximum set when the profile was made
#' (`clamp.dp`) are counted in the last row or column.
#'
#' By default only the autosomal table is returned. The sex chromosome tables
#' are stored separately and are added when `include.sex.chroms=TRUE`.
#' Summary objects store the tables compressed; they are decompressed on
#' access. There is no list method.
#'
#' @param x A [SCAN2][SCAN2-class] or [summary.SCAN2][summary.SCAN2-class]
#'   object with a depth profile.
#' @param include.sex.chroms If `TRUE`, add the counts for the sex
#'   chromosomes to the autosomal table.
#' @return A numeric matrix (a `table` for `SCAN2` objects) of position
#'   counts. When `include.sex.chroms=TRUE` but the object has no sex
#'   chromosome tables, an empty numeric vector.
#' @family scan2 object data access
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' tab <- dptab(x)
#' dim(tab)
#' # positions with single cell depth 10-12 and bulk depth 30-32
#' tab[11:13, 31:33]
setGeneric("dptab", function(x, include.sex.chroms=FALSE) standardGeneric("dptab"))
#' @rdname dptab
setMethod("dptab", "SCAN2", function(x, include.sex.chroms=FALSE) {
    dptab <- x@depth.profile$dptab
    if (include.sex.chroms)
        dptab <- dptab + base::Reduce(`+`, x@depth.profile$dptabs.sex)
    dptab
})

#' @rdname dptab
setMethod("dptab", "summary.SCAN2", function(x, include.sex.chroms=FALSE) {
    dptab <- decompress_dt(x@depth.profile$dptab)
    if (include.sex.chroms)
        dptab <- dptab + base::Reduce(`+`, lapply(x@depth.profile$dptabs.sex, decompress_dt))
    dptab
})


#' Number of base pairs with enough depth to call mutations
#'
#' Counts the genome positions where the single cell and the bulk both have
#' enough read depth for SNV calling and for indel calling, and the positions
#' covered by the bulk at all. Use it to report how much of the genome was
#' analyzed, or as the denominator of a per-base-pair rate.
#'
#' The counts come from [dptab()]. A position is analyzable for SNVs when its
#' single cell depth is at least `min.sc.dp` and its bulk depth at least
#' `min.bulk.dp` from the SNV static filter parameters; likewise for indels.
#' `bulk.accessible` counts positions with bulk depth above 0. Positions with
#' no bulk coverage are mostly unassayable (for example unassembled
#' regions), so they are left out to give a breadth of coverage of the
#' assayable genome.
#'
#' `helper_analyzable_basepairs()` does the counting on a depth table and a
#' list of static filter parameters.
#'
#' @param x For `analyzable_basepairs()`: a [SCAN2][SCAN2-class] object, a
#'   [summary.SCAN2][summary.SCAN2-class] object, or a non-empty list of
#'   either. For `helper_analyzable_basepairs()`: unused.
#' @param include.sex.chroms If `TRUE`, include the sex chromosomes. By
#'   default only autosomes are counted.
#' @param dptab A depth table as returned by [dptab()]: rows are single cell
#'   depth, columns bulk depth, both starting at 0.
#' @param sfps Static filter parameters: a list with elements `snv` and
#'   `indel`, each a list with `min.sc.dp` and `min.bulk.dp`.
#' @return A named numeric vector with elements `snv`, `indel` and
#'   `bulk.accessible` (base pairs). For a list of objects, a matrix with one
#'   row per object, named by single cell ID. Warns when `min.sc.dp` is 0,
#'   because then the analyzable base pairs can exceed the bulk accessible
#'   ones.
#' @family scan2 object data access
#' @template ai-note
#' @export
#' @examples
#' s <- example_scan2(summary=TRUE)
#' analyzable_basepairs(s)
#' analyzable_basepairs(list(s, s))
#'
#' # The helper on a toy 5x5 depth table
#' helper_analyzable_basepairs(dptab=matrix(1, 5, 5),
#'     sfps=list(snv=list(min.sc.dp=2, min.bulk.dp=1),
#'               indel=list(min.sc.dp=3, min.bulk.dp=1)))
setGeneric("analyzable_basepairs", function(x, include.sex.chroms=FALSE) standardGeneric("analyzable_basepairs"))
#' @rdname analyzable_basepairs
setMethod("analyzable_basepairs", "SCAN2", function(x, include.sex.chroms=FALSE) {
    helper_analyzable_basepairs(x, dptab=dptab(x, include.sex.chroms=include.sex.chroms), sfps=x@static.filter.params)
})

#' @rdname analyzable_basepairs
setMethod("analyzable_basepairs", "summary.SCAN2", function(x, include.sex.chroms=FALSE) {
    helper_analyzable_basepairs(x, dptab=dptab(x, include.sex.chroms=include.sex.chroms), sfps=x@static.filters$params)
})

#' @rdname analyzable_basepairs
setMethod("analyzable_basepairs", "list", function(x, include.sex.chroms=FALSE) {
    check_scan2_list(x)
    do.call(rbind, lapply(setNames(x, name(x)), analyzable_basepairs, include.sex.chroms=include.sex.chroms))
})

#' @rdname analyzable_basepairs
#' @export
helper_analyzable_basepairs <- function(x, dptab, sfps) {
    sfp <- sfps$snv
    if (sfp$min.sc.dp == 0)
        warning('minimum single cell depth for SNV calling set to 0, analyzable basepairs may be > bulk accessible basepairs')
    snv.bp <- sum(dptab[(sfp$min.sc.dp+1):nrow(dptab), (sfp$min.bulk.dp+1):ncol(dptab)])

    sfp <- sfps$indel
    if (sfp$min.sc.dp == 0)
        warning('minimum single cell depth for indel calling set to 0, analyzable basepairs may be > bulk accessible basepairs')
    indel.bp <- sum(dptab[(sfp$min.sc.dp+1):nrow(dptab), (sfp$min.bulk.dp+1):ncol(dptab)])

    # IMPORTANT: dptab[,-1]: the first column is where bulk depth=0. In this (and most) project(s),
    # bulk depth is 0 at generally unassayable (even unassembled, e.g. chr22's p-arm) regions. It
    # is not useful to penalize PTA for not assaying these regions, as most would interpret a
    # breadth-of-coverage number as the coverage of the assayable genome.
    bulk.accessible.bp <- sum(dptab[,-1])

    c(snv=snv.bp, indel=indel.bp, bulk.accessible=bulk.accessible.bp)
}


#' Allele balance correlation between germline sites by distance
#'
#' Returns how strongly the allele balance at two heterozygous germline SNPs
#' (hSNPs) is correlated as a function of the distance between them: the
#' correlation implied by the fitted allele balance model, the correlation
#' observed between neighboring hSNPs, or both. Use it to check that the
#' model fit matches the data; [plot_abmodel_cov()] plots it.
#'
#' Distances are 20 points spaced evenly on a log scale from 10 bp to 100 kb.
#' * `fit`: the covariance function [K_func()] of the Gaussian process at
#'   each distance, using the parameters averaged over autosomes
#'   (`ab_fits(x, type="mean")`), divided by its value at distance 0, so
#'   that it is a correlation.
#' * `neighbor`: the mean (over autosomes) observed correlation of phased
#'   VAFs between adjacent hSNPs, with pairs binned by distance, from
#'   [approx_abmodel_covariance()].
#' * `neighbor.corrected`: the same after an approximate correction for the
#'   binomial sampling noise of read counts, also from
#'   [approx_abmodel_covariance()].
#' * `all`: all three.
#'
#' Sex chromosomes are excluded. For a [SCAN2][SCAN2-class] object the
#' neighbor correlations are computed from the object's training sites, which
#' takes some time; a [summary.SCAN2][summary.SCAN2-class] object stores
#' them. The list method always returns `type="fit"` and ignores `type`.
#'
#' `helper_abmodel_cov()` builds the table from the averaged parameters and
#' the neighbor table.
#'
#' @param x A [SCAN2][SCAN2-class] object, a
#'   [summary.SCAN2][summary.SCAN2-class] object, or a non-empty list whose
#'   elements are all `SCAN2` or all `summary.SCAN2` objects.
#' @param type Which curve to return: `"fit"`, `"neighbor"`,
#'   `"neighbor.corrected"` or `"all"`.
#' @param ab.params Allele balance model parameters with elements `a`, `b`,
#'   `c` and `d`, as returned by `ab_fits(x, type="mean")`.
#' @param approx A data.table from [approx_abmodel_covariance()] with
#'   columns `chr`, `bin.max`, `observed.cor` and `corrected.cor`. Its bins
#'   must match `at`.
#' @param single.cell The single cell ID, used as a column name.
#' @param at Distances (bp) at which to evaluate the fitted curve.
#' @param sex.chroms Chromosome names to exclude from `approx`.
#' @return A data.frame with a `dist` column (bp) and, for a single `type`,
#'   one column named by the single cell ID. For `type="all"`, columns
#'   `neighbor`, `neighbor.corrected` and `fit`. For a list of objects, a
#'   `dist` column and one `fit` column per object.
#' @family scan2 object data access
#' @template ai-note
#' @export
#' @examples
#' s <- example_scan2(summary=TRUE)
#' abmodel_cov(s, type="all")
#' abmodel_cov(list(s, s))
setGeneric("abmodel_cov", function(x, type=c('fit', 'neighbor', 'neighbor.corrected', 'all')) standardGeneric("abmodel_cov"))
#' @rdname abmodel_cov
setMethod("abmodel_cov", "SCAN2", function(x, type=c('fit', 'neighbor', 'neighbor.corrected', 'all')) {
    helper_abmodel_cov(
        single.cell=name(x),
        ab.params=ab_fits(x, type='mean'),
        approx=approx_abmodel_covariance(x, bin.breaks=c(1, 10^seq(1,5,length.out=20))),
        # ensure approx and fit are computed at same distance points. note the missing
        # leading "1", which is only relevant for defining the left boundary of the first
        # bin.
        at=10^seq(1,5,length.out=20),  
        type=type,
        sex.chroms=get_sex_chroms(x))
})

#' @rdname abmodel_cov
setMethod("abmodel_cov", "summary.SCAN2", function(x, type=c('fit', 'neighbor', 'neighbor.corrected', 'all')) {
    helper_abmodel_cov(
        single.cell=name(x),
        ab.params=ab_fits(x, type='mean'),
        approx=x@training.data$neighbor.cov.approx.full,
        type=type,
        sex.chroms=get_sex_chroms(x))
})

#' @rdname abmodel_cov
setMethod("abmodel_cov", "list", function(x, type=c('fit', 'neighbor', 'neighbor.corrected')) {
    check_scan2_list(x)
    
    ret <- lapply(x, abmodel_cov)
    ret <- cbind(ret[[1]][,'dist'], do.call(cbind, lapply(ret, function(abcov) abcov[,2,drop=FALSE])))
    colnames(ret)[1] <- 'dist'
    ret
})


#' @rdname abmodel_cov
#' @export
helper_abmodel_cov <- function(ab.params, approx, single.cell, at=10^seq(1,5,length.out=20), type=c('fit', 'neighbor', 'neighbor.corrected', 'all'), sex.chroms=c()) {
    type <- match.arg(type)
    ret <- data.frame(dist=at)
    if (type == 'neighbor' || type == 'all') {
        n <- as.data.frame(approx[!(chr %in% sex.chroms), mean(observed.cor, na.rm=TRUE), by=bin.max])
        ret <- cbind(ret, neighbor=n[,2])
    }
    if (type == 'neighbor.corrected' || type == 'all') {
        nc <- as.data.frame(approx[!(chr %in% sex.chroms), mean(corrected.cor, na.rm=TRUE), by=bin.max])
        ret <- cbind(ret, neighbor.corrected=nc[,2])
    }
    if (type == 'fit' || type == 'all') {
        f <- data.frame(d=at, cov=K_func(x=at, y=0, a=ab.params$a, b=ab.params$b, c=ab.params$c, d=ab.params$d)/(exp(ab.params$a)+exp(ab.params$c)))
        ret <- cbind(ret, fit=f[,2])
    }

    if (type != 'all')
        setNames(ret, c('dist', single.cell))
    else
        ret
}


# Return AB model parameter fits
# IMPORTANT: when type=mean, sex chromosomes are excluded
#' Allele balance model parameters
#'
#' Returns the fitted parameters `a`, `b`, `c` and `d` of the allele balance
#' Gaussian process, one set per chromosome or averaged over autosomes. These
#' parameters set how quickly allele balance changes along the genome.
#'
#' The model is fitted separately on each chromosome (see
#' [K_func()] for the covariance function the parameters belong to).
#' `type="mean"` averages every parameter column over chromosomes, leaving
#' out the sex chromosomes; summary objects also carry the fit's `logp`,
#' which is averaged too. `type="chromosome"` returns `a`, `b`, `c` and `d`
#' for each chromosome.
#'
#' `helper_ab_fits()` does this on a parameter table.
#'
#' @param x A [SCAN2][SCAN2-class] object, a
#'   [summary.SCAN2][summary.SCAN2-class] object, or a non-empty list whose
#'   elements are all `SCAN2` or all `summary.SCAN2` objects.
#' @param type `"chromosome"` for one row per chromosome or `"mean"` for one
#'   row averaged over autosomes.
#' @param keep.cols If `TRUE`, add a `sample` column (and, for
#'   `type="chromosome"`, a `chromosome` column). If `FALSE`, chromosome
#'   names are the row names. The list method defaults to `TRUE` so that the
#'   rows of different cells can be told apart.
#' @param ab.params A data.frame of parameters with one row per chromosome,
#'   chromosome names as row names and columns `a`, `b`, `c`, `d`.
#' @param single.cell The single cell ID for the `sample` column.
#' @param sex.chroms Chromosome names left out of the mean.
#' @return A data.frame of parameters. For a list of objects, a data.table
#'   of the rows of all objects.
#' @family scan2 object data access
#' @template ai-note
#' @export
#' @examples
#' s <- example_scan2(summary=TRUE)
#' ab_fits(s)
#' ab_fits(s, type="mean")
#' ab_fits(list(s, s))
#'
#' # The helper on a toy parameter table
#' p <- data.frame(a=1:2, b=3:4, c=5:6, d=7:8, row.names=c("1", "X"))
#' helper_ab_fits(p, single.cell="cell1", type="mean", sex.chroms="X")
setGeneric("ab_fits", function(x, type=c('chromosome', 'mean'), keep.cols=FALSE) standardGeneric("ab_fits"))
#' @rdname ab_fits
setMethod("ab_fits", "SCAN2", function(x, type=c('chromosome', 'mean'), keep.cols=FALSE) {
    helper_ab_fits(ab.params=x@ab.fits, single.cell=name(x),
        sex.chroms=get_sex_chroms(x), type=type, keep.cols=keep.cols)
})

#' @rdname ab_fits
setMethod("ab_fits", "summary.SCAN2", function(x, type=c('chromosome', 'mean'), keep.cols=FALSE) {
    helper_ab_fits(ab.params=x@ab.fits$params, single.cell=name(x),
        sex.chroms=get_sex_chroms(x), type=type, keep.cols=keep.cols)
})

# NOTE: for the list method, keep.cols=TRUE by default
#' @rdname ab_fits
setMethod("ab_fits", "list", function(x, type=c('chromosome', 'mean'), keep.cols=TRUE) {
    check_scan2_list(x)
    
    ret <- rbindlist(lapply(x, ab_fits, type=type, keep.cols=keep.cols))
    ret
})

#' @rdname ab_fits
#' @export
helper_ab_fits <- function(ab.params, single.cell, type=c('chromosome', 'mean'), sex.chroms=c(), keep.cols=FALSE) {
    type <- match.arg(type)
    if (type == 'mean') {
        ret <- t(colMeans(ab.params[!(rownames(ab.params) %in% sex.chroms),]))
    } else if (type == 'chromosome') {
        ret <- data.frame(chromosome=rownames(ab.params), ab.params[,c('a', 'b', 'c', 'd')])
    }
    ret <- data.frame(sample=single.cell, ret)
    # Get rid of the sample, chrom columns. 'chrom' col only exists for type=chromosome
    if (!keep.cols) {
        if (type == 'mean')
            ret <- ret[,-1]
        else if (type == 'chromosome')
            ret <- ret[,-(1:2)]
    }
    ret
}



# Return the raw data table with all metrics used to call mutations.
# When type=shared, a larger data.table (a superset of type=filtered) with
# fewer columns is returned.
#
# type=filtered is ignored for data(SCAN2). the whole @gatk table is returned.
#
# add.sample.column - adds an initial column with name(x).  it can be useful
#       to disable this for internal purposes where adding the extra column to
#       the entire table is very slow, but adding it later is fast due to post-
#       data() filtering (e.g., in passing())
#' Table of all candidate sites and their metrics
#'
#' Returns the main table of a SCAN2 object: one row per site, with the read
#' counts, allele balance estimates, filter results and call status used to
#' call mutations. Use it to look at any site, not only the calls.
#'
#' For a [SCAN2][SCAN2-class] object this is the whole `@gatk` table, and
#' `type="filtered"` changes nothing. A [summary.SCAN2][summary.SCAN2-class]
#' object keeps only a subset of sites, compressed, and `data()`
#' decompresses it, which takes a moment.
#'
#' `type="shared"` returns fewer columns, enough to look for mutations
#' shared between cells (see [shared()]): `sample`, `chr`, `pos`, `refnt`,
#' `altnt`, `muttype`, `mutsig`, `af`, `scalt`, `dp`, `abc.pv`, `balt`,
#' `bulk.dp`, `resampled.training.site`, `pass`, `rescue` and
#' `training.pass`. For a summary object it also adds the larger set of
#' sites kept for this purpose, without duplicates, sorted by position.
#'
#' When scan2 is attached, this generic masks [utils::data()]; call
#' `utils::data()` to load package datasets.
#'
#' `helper_data()` does the column selection on a plain table.
#'
#' @param object A [SCAN2][SCAN2-class] or
#'   [summary.SCAN2][summary.SCAN2-class] object.
#' @param type `"filtered"` for all columns, or `"shared"` for the reduced
#'   columns (and, for summaries, extra sites) described in Details.
#' @param add.sample.column If `TRUE`, add a first column `sample` with the
#'   single cell ID. Adding it to a large table is slow, so internal code
#'   that filters the table first turns it off. Not used with
#'   `type="shared"`, which always has `sample`.
#' @param tab A data.table of sites, such as the `@gatk` slot.
#' @param single.cell The single cell ID for the `sample` column.
#' @return A data.table with one row per site.
#' @usage NULL
#' @family scan2 object data access
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' d <- data(x)
#' dim(d)
#' head(d[, .(sample, chr, pos, refnt, altnt, muttype, af, dp, pass)])
#'
#' s <- example_scan2(summary=TRUE)
#' head(data(s, type="shared"))
setGeneric("data", function(object, type=c('filtered', 'shared'), add.sample.column=TRUE) standardGeneric("data"))
#' @rdname data
setMethod("data", "SCAN2", function(object, type=c('filtered', 'shared'), add.sample.column=TRUE) {
    helper_data(object@gatk, single.cell=name(object), type=type, add.sample.column=add.sample.column)
})

#' @rdname data
setMethod("data", "summary.SCAN2", function(object, type=c('filtered', 'shared'), add.sample.column=TRUE) {
    type <- match.arg(type)

    ret <- helper_data(decompress_dt(object@gatk), single.cell=name(object), type=type, add.sample.column=add.sample.column)
    if (type == 'shared') {
        ordered.chroms <- ret[!duplicated(chr),chr]
        # N.B. for type=shared, the number of columns taken from GATK is a subset.
        # This is already handled by helper_data(type), so the rbind below succeeds.
        ret <- rbind(ret,
            helper_data(decompress_dt(object@gatk.shared), single.cell=name(object), type=type, add.sample.column=add.sample.column))
        # remove duplicate rows and sort table
        ret <- ret[!duplicated(paste(chr, pos, refnt, altnt))]
        ret[, chr := factor(chr, levels=ordered.chroms, ordered=TRUE)]
        ret <- ret[order(chr, pos, refnt, altnt)]
        ret[, chr := as.character(chr)]
    }
    ret
})

#' @rdname data
#' @export
helper_data <- function(tab, single.cell, type=c('filtered', 'shared'), add.sample.column=TRUE) {
    type <- match.arg(type)
    if (type == 'filtered') {
        if (add.sample.column)
            data.table(sample=single.cell, tab)
        else
            tab
    } else if (type == 'shared') {
        tab[, .(sample=single.cell, chr, pos, refnt, altnt, muttype, mutsig, af, scalt, dp, abc.pv, balt, bulk.dp, resampled.training.site, pass, rescue, training.pass)]
    }
}


# Return SCAN2 somatic mutation calls.  The default is to return VAF-based calls
# (i.e., "first-pass" calls).  passtype=rescued returns ONLY rescued calls and
# passtype=any returns both.  See the convenience wrappers rescued() and all_calls()

#' Somatic mutation calls
#'
#' Returns the somatic mutations called in a cell: by default the VAF-based
#' calls, optionally the calls rescued by mutation signature, or both. This is
#' the usual way to get the calls out of a SCAN2 object.
#'
#' `passtype="vafbased"` returns sites with `pass == TRUE`, the first-pass
#' calls made by [call_mutations()]. `passtype="rescued"` returns sites with
#' `rescue == TRUE`, the extra calls made by [mutsig_rescue()].
#' `passtype="any"` returns both. `rescued()` and `all_calls()` are
#' shortcuts for `passtype="rescued"` and `passtype="any"`.
#'
#' For a [summary.SCAN2][summary.SCAN2-class] object the calls come from a
#' small uncompressed table, so this is fast. For a list of objects, the
#' calls of all objects are stacked into one table.
#'
#' With `combine.mnv=TRUE`, SNV calls at adjacent positions are merged into
#' one multi-nucleotide variant row by [helper_combine_mnv()] (see [mnv()]).
#'
#' @inheritParams name
#' @param muttype Which mutation type to return: `"both"`, `"snv"` or
#'   `"indel"`.
#' @param passtype `"vafbased"`, `"rescued"` or `"any"`; see Details.
#' @param combine.mnv If `TRUE`, merge adjacent SNV calls into MNVs.
#' @return A data.table with one row per call: a `sample` column followed by
#'   all columns of [data()]. If there are no calls, a table with 0 rows and
#'   the same columns.
#' @family scan2 object data access
#' @template ai-note
#' @export
#' @examples
#' s <- example_scan2(summary=TRUE)
#' # The small example region has no calls, so these tables have 0 rows
#' passing(s)
#' passing(s, muttype="snv", combine.mnv=TRUE)
#' rescued(s)
#' all_calls(list(s, s))
setGeneric("passing", function(x, muttype=c('both', 'snv', 'indel'), passtype=c('vafbased', 'rescued', 'any'), combine.mnv=FALSE) standardGeneric("passing"))
#' @rdname passing
setMethod("passing", "SCAN2", function(x, muttype=c('both', 'snv', 'indel'), passtype=c('vafbased', 'rescued', 'any'), combine.mnv=FALSE) {
    mt <- match.arg(muttype)
    if (mt == 'both')
        mt <-c('snv', 'indel')
    passtype <- match.arg(passtype)

    # Don't add the sample column to the ENTIRE @gatk table in data(), instead
    # add it after filtering down to only pass=TRUE sites.
    if (passtype == 'vafbased')
        ret <- data(x, add.sample.column=FALSE)[pass == TRUE & muttype %in% mt]
    else if (passtype == 'rescued')
        ret <- data(x, add.sample.column=FALSE)[rescue == TRUE & muttype %in% mt]
    else if (passtype == 'any')
        ret <- data(x, add.sample.column=FALSE)[pass == TRUE | rescue == TRUE & muttype %in% mt]
    
    zero.rows <- nrow(ret) == 0

    if (!zero.rows && combine.mnv && 'snv' %in% mt)
        ret <- helper_combine_mnv(ret)

    # Add the sample column
    ret <- data.table(sample=name(x), ret)

    # However, if ret was a 0-row table, the above line just made a 1-row table
    # with all NA values filled in except for sample.  But we still want to run
    # the above sample=name(x) line because the empty table format should match
    # the expected column format.
    if (zero.rows)
        ret[-1]
    else
        ret
})

#' @rdname passing
setMethod("passing", "summary.SCAN2", function(x, muttype=c('both', 'snv', 'indel'), passtype=c('vafbased', 'rescued', 'any'), combine.mnv=FALSE) {
    # Summary objects have a special, uncompressed data.table with all
    # calls that allows quick access without decompression.
    mt <- match.arg(muttype)
    if (mt == 'both')
        mt <-c('snv', 'indel')
    passtype <- match.arg(passtype)

    if (passtype == 'vafbased')
        ret <- x@gatk.calls[pass == TRUE & muttype %in% mt]
    else if (passtype == 'rescued')
        ret <- x@gatk.calls[rescue == TRUE & muttype %in% mt]
    else if (passtype == 'any')
        ret <- x@gatk.calls[pass == TRUE | rescue == TRUE & muttype %in% mt]

    # see data(SCAN2) above for why this is done
    zero.rows <- nrow(ret) == 0
    if (!zero.rows && combine.mnv && 'snv' %in% mt)
        ret <- helper_combine_mnv(ret)

    ret <- data.table(sample=name(x), ret)
    if (zero.rows)
        ret[-1]
    else
        ret
})


#' @rdname mnv
#' @order 9
#' @export
helper_combine_mnv <- function(tab) {
    # retain whatever chromosome sort order `tab` had
    chr.order <- tab[!duplicated(chr), chr]
    tab.indel <- tab[muttype == 'indel']
    tab.noindel <- tab[muttype != 'indel']
    mnv.data <- helper_mnv(tab.noindel, return.rowids=TRUE)
    tab.mnv <- mnv.data$tab
    if (nrow(tab.mnv) > 0) {
        tab.noindel <- tab.noindel[-mnv.data$rowids,]
    }
    ret <- rbind(tab.indel, tab.noindel, tab.mnv)[order(factor(chr, levels=chr.order), pos)]
    ret
}


#' @rdname passing
setMethod("passing", "list", function(x, muttype=c('both', 'snv', 'indel'), passtype=c('vafbased', 'rescued', 'any'), combine.mnv=FALSE) {
    check_scan2_list(x)
    
    rbindlist(lapply(x, function(x) {
        tab <- passing(x, muttype=muttype, passtype=passtype, combine.mnv=combine.mnv)
        # the data table contains a column named after the single cell ID.  cannot
        # leave this in or else data.table will complain about different column
        # names between tables. (it is also useless)
        tab[[name(x)]] <- NULL  
        tab
    }))
})

# Return mutsig-rescued calls. Just an alias for passing(., passtype=rescued)
#' @rdname passing
#' @export
setGeneric("rescued", function(x, muttype=c('both', 'snv', 'indel')) standardGeneric("rescued"))
#' @rdname passing
setMethod("rescued", "SCAN2", function(x, muttype=c('both', 'snv', 'indel'))
    passing(x, muttype=muttype, passtype='rescued')
)
#' @rdname passing
setMethod("rescued", "summary.SCAN2", function(x, muttype=c('both', 'snv', 'indel'))
    passing(x, muttype=muttype, passtype='rescued')
)
#' @rdname passing
setMethod("rescued", "list", function(x, muttype=c('both', 'snv', 'indel'))
    passing(x, muttype=muttype, passtype='rescued')
)

# Return CANDIDATES for mutsig rescued calls.  The actual calls are included;
# remove them by rescue=F.

#' Candidates for rescue by mutation signature
#'
#' Returns the sites considered for rescue by mutation signature: likely
#' somatic sites that did not pass VAF-based calling. The sites that were
#' rescued are included; drop them with `rescue == FALSE` to keep only the
#' candidates that were not rescued.
#'
#' Candidates are the sites with `rescue.candidate == TRUE`, set by
#' [mutsig_rescue()]. For a list of objects, the tables of all objects are
#' stacked.
#'
#' `helper_rescue_candidates()` does the selection on a plain table.
#'
#' @inheritParams passing
#' @param tab A data.table of sites with columns `muttype` and
#'   `rescue.candidate`.
#' @return A data.table with one row per candidate and a `sample` column.
#'   With no candidates, 0 rows with the same columns.
#' @family scan2 object data access
#' @template ai-note
#' @export
#' @examples
#' s <- example_scan2(summary=TRUE)
#' rc <- rescue_candidates(s, muttype="snv")
#' nrow(rc)
#' # candidates that were not rescued
#' rc[rescue == FALSE]
setGeneric("rescue_candidates", function(x, muttype=c('both', 'snv', 'indel')) standardGeneric("rescue_candidates"))
#' @rdname rescue_candidates
setMethod("rescue_candidates", "SCAN2", function(x, muttype=c('both', 'snv', 'indel')) {
    ret <- helper_rescue_candidates(data(x, add.sample.column=FALSE), muttype=muttype)
    # see data(SCAN2) above for why this is done
    zero.rows <- nrow(ret) == 0
    ret <- data.table(sample=name(x), ret)
    if (zero.rows)
        ret[-1]
    else
        ret
})
#' @rdname rescue_candidates
setMethod("rescue_candidates", "summary.SCAN2", function(x, muttype=c('both', 'snv', 'indel'))
    helper_rescue_candidates(data.table(sample=name(x), x@gatk.calls), muttype=muttype)
)
#' @rdname rescue_candidates
setMethod("rescue_candidates", "list", function(x, muttype=c('both', 'snv', 'indel')) {
    check_scan2_list(x)
    rbindlist(lapply(x, function(object) {
        tab <- rescue_candidates(object, muttype=muttype)
        # the data table contains a column named after the single cell ID.  cannot
        # leave this in or else data.table will complain about different column
        # names between tables. (it is also useless)
        tab[[name(object)]] <- NULL  
        tab
    }))
})
#' @rdname rescue_candidates
#' @export
helper_rescue_candidates <- function(tab, muttype=c('both', 'snv', 'indel')) {
    muttype <- match.arg(muttype)
    if (muttype == 'both')
        muttype <- c('snv', 'indel')
    allowed.muttypes <- muttype

    tab[muttype %in% allowed.muttypes & rescue.candidate == TRUE]
}


# Return any call (either VAF-based or mutsig-rescued). Just an alias for passing(., passtype=any)
#' @rdname passing
#' @export
setGeneric("all_calls", function(x, muttype=c('both', 'snv', 'indel')) standardGeneric("all_calls"))
#' @rdname passing
setMethod("all_calls", "SCAN2", function(x, muttype=c('both', 'snv', 'indel'))
    passing(x, muttype=muttype, passtype='any')
)
#' @rdname passing
setMethod("all_calls", "summary.SCAN2", function(x, muttype=c('both', 'snv', 'indel'))
    passing(x, muttype=muttype, passtype='any')
)
#' @rdname passing
setMethod("all_calls", "list", function(x, muttype=c('both', 'snv', 'indel'))
    passing(x, muttype=muttype, passtype='any')
)



# Several methods for finding shared mutations (which is different from
# clonal mutation detection, which we define as being present in bulk).
#
# methods:
#   calls - return a data.table of somatic mutations that are PASSed by
#           SCAN2 in more than one cell.  Can detect n-way sharing.
#   classifier - a simple classifier scheme based on Ganz et al 2024 to
#           find shared mutations that are PASSed in one cell but not
#           in another.  Can only detect 2-way sharing.  Increased
#           sensitivity compared to method=calls since it does not require
#           a PASSing status in both cells.
#
# In all cases, returns a data.table with various amounts of information.
# Among the information guaranteed to be present is:
#   - chr, pos, refnt, altnt, muttype, mutsig, (single cell) af, dp
#   - n.way - the number of cell sharing the mutation
#   - samples - a "&"-separated list of sample names sharing the mutation

#' Mutations shared between cells
#'
#' Finds somatic mutations present in more than one cell of a list. Shared
#' mutations are different from clonal mutations, which SCAN2 defines as
#' present in the bulk.
#'
#' Two methods are available:
#' * `"calls"`: mutations that are VAF-based calls ([passing()]) in two or
#'   more cells. Finds sharing among any number of cells.
#' * `"classifier"`: for every pair of cells, [shared_classifier()] marks a
#'   site as shared when it is a call in at least one of the two cells and
#'   has enough alt reads in both, a simple scheme based on Ganz et al.
#'   (2024). It is more sensitive than `"calls"` because only one cell needs
#'   to call the mutation, but it only finds 2-way sharing.
#'
#' The classifier decompresses [data()] with `type="shared"` for every
#' object at once: about 20 MB per summary object and about 500 MB per full
#' `SCAN2` object, plus about 1 GB while comparing a pair. Prefer summary
#' objects, and use fewer than about 25 full objects.
#'
#' @param x A non-empty list whose elements are all
#'   [SCAN2][SCAN2-class] or all [summary.SCAN2][summary.SCAN2-class]
#'   objects. There is only a list method.
#' @param muttype Which mutation type to consider: `"both"`, `"snv"` or
#'   `"indel"`.
#' @param method `"calls"` or `"classifier"`; see Details.
#' @return A data.table that always has the columns `chr`, `pos`, `refnt`,
#'   `altnt`, `muttype`, `mutsig`, the single cell `af` and `dp`, `n.way`
#'   (the number of cells sharing the mutation) and `samples` (the sharing
#'   cells' names joined by `&`). With `method="calls"` there is one row per
#'   cell carrying the mutation, with a `sample` column. With
#'   `method="classifier"` there is one row per shared pair, with columns
#'   from both cells suffixed `.x` and `.y`, and `n.way` is always 2.
#' @family scan2 object data access
#' @template ai-note
#' @export
#' @examples
#' s <- example_scan2(summary=TRUE)
#' # With only one example cell (used twice), no mutations are shared
#' shared(list(s, s))
setGeneric("shared", function(x, muttype=c('both', 'snv', 'indel'), method=c('calls', 'classifier')) standardGeneric("shared"))
#' @rdname shared
setMethod("shared", 'list', function(x, muttype=c('both', 'snv', 'indel'), method=c('calls', 'classifier')) {
    muttype <- match.arg(muttype)
    method <- match.arg(method)
    check_scan2_list(x)

    if (method == 'calls') {
        calls <- passing(x, muttype=muttype)
        ret <- calls[, .(sample, muttype, mutsig, af, dp, n.way=length(sample), samples=paste(sample, collapse='&')), by=.(chr, pos, refnt, altnt)][n.way > 1]
    } else if (method == 'classifier') {
        allowed.muttypes <- muttype
        if (muttype == 'both')
            allowed.muttypes <- c("snv", 'indel')

        # Uncompress everything once and take a small subset of the columns.
        # For summary.SCAN2 objects, typically ~20 Mb of RAM per object, easily scalable to 100s of objects.
        # For SCAN2 objects, typically ~500 Mb of RAM per object, so limit analyses to <25 objects.
        # Note that the inner loop creates approx. 2 data() copies at a time, so ~1 Gb of temp
        # memory usage per comparison.
        datas <- lapply(x, function(object) {
            ret <- data(object, type='shared')[muttype %in% allowed.muttypes]
            # index tables once to avoid rekeying by merge() O(N^2) times
            # shared_classifier() requires that setindex() has been called
            setindex(ret, chr, pos, refnt, altnt)
            ret
        })
        ret <- rbindlist(lapply(seq_along(x), function(i) {
            rbindlist(lapply(i+seq_along(x[-(1:i)]), function(j) {
                ret <- shared_classifier(datas[[i]], datas[[j]])
                ret[classification == 'shared'][, c('n.way', 'samples') :=
                    list(2, paste(sample.x, sample.y, sep='&'))]
            }))
        }))
    } 

    ret
})



# Return all training heterozygous SNPs.

#' Germline heterozygous sites used to train the allele balance model
#'
#' Returns the training sites: germline heterozygous SNPs (hSNPs) and indels
#' (hIndels) whose phase is known. The allele balance model is trained on the
#' hSNPs, and resampled training sites are used to estimate sensitivity.
#'
#' Training sites are the rows of [data()] with `training.site == TRUE`.
#' Germline indels are marked as training sites but are not used to fit the
#' allele balance model. There is no list method.
#'
#' `helper_training()` does the selection on a plain table.
#'
#' @param object A [SCAN2][SCAN2-class] or
#'   [summary.SCAN2][summary.SCAN2-class] object.
#' @param muttype Which site type to return: `"both"`, `"snv"` or
#'   `"indel"`.
#' @param data A data.table of sites with columns `training.site` and
#'   `muttype`.
#' @param single.cell Unused.
#' @return A data.table with one row per training site, with all columns of
#'   [data()].
#' @family scan2 object data access
#' @template ai-note
#' @export
#' @examples
#' s <- example_scan2(summary=TRUE)
#' tr <- training(s, muttype="snv")
#' nrow(tr)
#' head(tr[, .(chr, pos, refnt, altnt, af, phased.gt)])
setGeneric("training", function(object, muttype=c('both', 'snv', 'indel')) standardGeneric("training"))
#' @rdname training
setMethod("training", "SCAN2", function(object, muttype=c('both', 'snv', 'indel')) {
    helper_training(data=data(object), muttype=muttype, single.cell=name(object))
})

#' @rdname training
setMethod("training", "summary.SCAN2", function(object, muttype=c('both', 'snv', 'indel')) {
    helper_training(data=data(object), muttype=muttype, single.cell=name(object))
})

#' @rdname training
#' @export
helper_training <- function(data, single.cell, muttype=c('both', 'snv', 'indel')) {
    mt <- match.arg(muttype)

    if (mt == 'both')
        mt <-c('snv', 'indel')

    data[training.site == TRUE & muttype %in% mt]
}



# Return the raw data table with all metrics used to call mutations.

#' Mutation spectrum of the somatic calls
#'
#' Counts the VAF-based somatic calls of a cell in the 96 single base
#' substitution channels (SBS96) or the 83 indel channels (ID83). Use it to
#' compare spectra between cells or to fit mutation signatures.
#'
#' Only VAF-based calls are used (`passing(x)`), not calls rescued by
#' signature. SBS96 counts SNVs and ID83 counts indels. Every channel is
#' reported, including those with 0 calls, in the channel order of [sbs96()]
#' and [id83()].
#'
#' With `fraction=TRUE` the spectrum is divided by its total, after adding
#' `eps` to every channel; see [as_spectrum()]. When there are no calls,
#' counts (all 0) are returned even with `fraction=TRUE`.
#'
#' `helper_mutsig()` does this on a table of calls.
#'
#' @param x A [SCAN2][SCAN2-class] object, a
#'   [summary.SCAN2][summary.SCAN2-class] object, or a non-empty list whose
#'   elements are all `SCAN2` or all `summary.SCAN2` objects.
#' @param sigtype `"sbs96"` for SNVs or `"id83"` for indels.
#' @param eps Number added to every channel before conversion to fractions.
#'   Ignored when `fraction=FALSE`.
#' @param fraction If `TRUE`, return fractions that sum to 1 instead of
#'   counts.
#' @param passtab A data.table of calls with columns `muttype` and `mutsig`,
#'   such as from [passing()].
#' @param single.cell The single cell ID, used as the column name.
#' @return A one-column matrix with one row per channel (96 or 83), named by
#'   channel, and the column named by the single cell ID. For a list of
#'   objects, one column per object.
#' @family scan2 object data access
#' @template ai-note
#' @export
#' @examples
#' s <- example_scan2(summary=TRUE)
#' head(mutsig(s))
#' dim(mutsig(list(s, s), sigtype="id83"))
#'
#' # The helper on three toy SNV calls
#' calls <- data.table::data.table(muttype="snv",
#'     mutsig=c("ACA:C>A", "TCG:C>T", "TCG:C>T"))
#' sp <- helper_mutsig(calls, single.cell="cell1", fraction=TRUE)
#' sp[sp > 0, , drop=FALSE]
setGeneric("mutsig", function(x, sigtype=c('sbs96', 'id83'), eps=0, fraction=FALSE) standardGeneric("mutsig"))
#' @rdname mutsig
setMethod("mutsig", "SCAN2", function(x, sigtype=c('sbs96', 'id83'), eps=0, fraction=FALSE) {
    helper_mutsig(passing(x, muttype='both'), single.cell=name(x), sigtype=sigtype, eps=eps, fraction=fraction)
})

#' @rdname mutsig
setMethod("mutsig", "summary.SCAN2", function(x, sigtype=c('sbs96', 'id83'), eps=0, fraction=FALSE) {
    helper_mutsig(passing(x, muttype='both'), single.cell=name(x), sigtype=sigtype, eps=eps, fraction=fraction)
})

#' @rdname mutsig
setMethod("mutsig", "list", function(x, sigtype=c('sbs96', 'id83'), eps=0, fraction=FALSE) {
    check_scan2_list(x)
    
    do.call(cbind, lapply(x, mutsig, sigtype=sigtype, eps=eps, fraction=fraction))
})

#' @rdname mutsig
#' @export
helper_mutsig <- function(passtab, single.cell, sigtype=c('sbs96', 'id83'), eps=0, fraction=FALSE) {
    sigtype <- match.arg(sigtype)
    if (sigtype == 'sbs96') {
        ret <- as_spectrum(sbs96(passtab[muttype == 'snv']$mutsig), eps=eps, fraction=fraction)
    } else if (sigtype == 'id83') {
        ret <- as_spectrum(id83(passtab[muttype == 'indel']$mutsig), eps=eps, fraction=fraction)
    }
    ret <- as.matrix(ret)
    colnames(ret) <- single.cell
    ret
}


# Distribution of allele balance (approximated by density()), either measured
# by the allele balance model (type=ab) or measured by the raw VAF distribution
# at het SNPs.
#
# Note only SNVs are used here since the purpose of these plots is to evaluate
# evenness of amplification. Indels, which are more difficult to align than SNVs,
# are known to be affected by reference bias so would likely skew or widen the
# distribution.

#' Distribution of allele balance at germline heterozygous SNPs
#'
#' Returns a smoothed density of allele balance at the training hSNPs, either
#' the raw VAF or the allele balance estimated by the model. A narrow peak at
#' 0.5 means even amplification of the two alleles. [plot_ab_distn()] plots
#' it.
#'
#' Only hSNP training sites are used: indels suffer from reference bias,
#' which would skew or widen the distribution. With `type="ab"`, the model's
#' estimate `gp.mu` (on the logit scale) is mapped to \[0, 1\] with the
#' logistic function. The density is computed by [stats::density()] on
#' \[0, 1\] with bandwidth `adjust=1/5`, from a binned summary of the values,
#' which may warn that the bandwidth ignores the weights.
#'
#' For a [SCAN2][SCAN2-class] object the binned summary is computed on the
#' fly by [summarize_ab_distn()], which prints a message; a
#' [summary.SCAN2][summary.SCAN2-class] object stores it.
#'
#' `helper_ab_distn()` computes the density from a stored summary.
#'
#' @param x A [SCAN2][SCAN2-class] object, a
#'   [summary.SCAN2][summary.SCAN2-class] object, or a non-empty list whose
#'   elements are all `SCAN2` or all `summary.SCAN2` objects.
#' @param type `"af"` for the observed VAF or `"ab"` for the model's allele
#'   balance estimate.
#' @param ab An allele balance summary as made by [summarize_ab_distn()].
#' @param single.cell The single cell ID, used as the column name.
#' @return A two-column matrix: the grid of 512 values on \[0, 1\] (column
#'   named `af` or `ab`) and the density (column named by the single cell ID).
#'   For a list of objects, the grid and one density column per object.
#' @family scan2 object data access
#' @template ai-note
#' @export
#' @examples
#' s <- example_scan2(summary=TRUE)
#' head(ab_distn(s))
#' head(ab_distn(list(s, s), type="ab"))
setGeneric("ab_distn", function(x, type=c('af', 'ab')) standardGeneric("ab_distn"))
#' @rdname ab_distn
setMethod("ab_distn", "SCAN2", function(x, type=c('af', 'ab')) {
    ab <- summarize_ab_distn(x)
    helper_ab_distn(ab=ab, type=type, single.cell=name(x))
})

#' @rdname ab_distn
setMethod("ab_distn", "summary.SCAN2", function(x, type=c('af', 'ab')) {
    helper_ab_distn(ab=x@ab.distn, type=type, single.cell=name(x))
})

#' @rdname ab_distn
#' @export
helper_ab_distn <- function(ab, single.cell, type=c('af', 'ab')) {
    type <- match.arg(type)
    ab <- ab$training.sites[[ifelse(type == 'ab', 'gp.mu', 'af')]]

    map.fn <- if (type == 'ab') function(x) 1/(1+exp(-x)) else identity
    ret <- approxify_to_density(ab, from=0, to=1, map.fn=map.fn, adjust=1/5)
    ret <- cbind(ret$x, ret$y)
    colnames(ret) <- c(type, single.cell)
    ret
}

#' @rdname ab_distn
setMethod("ab_distn", "list", function(x, type=c('af', 'ab')) {
    type <- match.arg(type)
    check_scan2_list(x)
    
    ret <- lapply(x, ab_distn, type=type)
    ret <- cbind(ret[[1]][,type], do.call(cbind, lapply(ret, function(ab) ab[,2,drop=FALSE])))
    colnames(ret)[1] <- type
    ret
})



#' Distribution of single cell read depth
#'
#' Returns how many genome positions have each single cell read depth. Use it
#' to judge coverage and its evenness; [plot_dp_distn()] plots it.
#'
#' The counts are the row sums of the autosomal [dptab()], so they include
#' positions at every bulk depth, including those without bulk coverage.
#' Depths above the maximum of the depth profile are counted in the last
#' row.
#'
#' `helper_dp_distn()` builds the matrix from a vector of counts.
#'
#' @param x A [SCAN2][SCAN2-class] object, a
#'   [summary.SCAN2][summary.SCAN2-class] object, or a non-empty list whose
#'   elements are all `SCAN2` or all `summary.SCAN2` objects.
#' @param dp Numeric vector of position counts; element `i` is the count at
#'   depth `i-1`.
#' @param single.cell The single cell ID, used as the column name.
#' @return A two-column matrix: `dp` (depth from 0) and the number of
#'   positions (column named by the single cell ID). For a list of objects,
#'   one count column per object.
#' @family scan2 object data access
#' @template ai-note
#' @export
#' @examples
#' s <- example_scan2(summary=TRUE)
#' d <- dp_distn(s)
#' d[25:35, ]
#' helper_dp_distn(c(10, 20, 5), single.cell="cell1")
setGeneric("dp_distn", function(x) standardGeneric("dp_distn"))
#' @rdname dp_distn
setMethod("dp_distn", "SCAN2", function(x) {
    helper_dp_distn(dp=rowSums(x@depth.profile$dptab), single.cell=name(x))
})

#' @rdname dp_distn
setMethod("dp_distn", "summary.SCAN2", function(x) {
    helper_dp_distn(dp=rowSums(decompress_dt(x@depth.profile$dptab)),single.cell=name(x))
})

#' @rdname dp_distn
#' @export
helper_dp_distn <- function(dp, single.cell) {
    ret <- cbind(0:(length(dp)-1), dp)
    colnames(ret) <- c('dp', single.cell)
    ret
}

#' @rdname dp_distn
setMethod("dp_distn", "list", function(x) {
    check_scan2_list(x)
    
    ret <- lapply(x, dp_distn)
    ret <- cbind(ret[[1]][,'dp'], do.call(cbind, lapply(ret, function(ab) ab[,2,drop=FALSE])))
    colnames(ret)[1] <- 'dp'
    ret
})



#' MAPD, a measure of amplification noise
#'
#' Returns the median absolute pairwise difference (MAPD) of a cell's binned
#' read counts: the median absolute difference between the log2 read count
#' ratios of adjacent bins. Lower is more even amplification. It is given as
#' a curve over bin sizes or as one canonical number. [plot_mapd()] plots the
#' curve.
#'
#' Autosomes and sex chromosomes are used. The canonical MAPD collapses the
#' binned counts 50-fold, corrects them for GC content with [gc_correct()] and
#' takes the MAPD of the GC-corrected ratios (see [compute_mapd()]). The
#' curve gives the MAPD at bin sizes that double from the smallest bins.
#'
#' For a [SCAN2][SCAN2-class] object the MAPDs are computed on the fly by
#' [summarize_mapd()]; a [summary.SCAN2][summary.SCAN2-class] object stores
#' them.
#'
#' @param x A [SCAN2][SCAN2-class] object, a
#'   [summary.SCAN2][summary.SCAN2-class] object, or a non-empty list whose
#'   elements are all `SCAN2` or all `summary.SCAN2` objects.
#' @param type `"curve"` for MAPD by bin size or `"canonical"` for one
#'   number.
#' @return For `type="curve"`, a data.frame with columns `binsize` (bp) and
#'   the MAPD (named by the single cell ID); for a list, a matrix with a
#'   `binsize` column and one column per object (an error if the bin sizes
#'   differ). For `type="canonical"`, a number named by the single cell ID;
#'   for a list, a named numeric vector.
#' @family scan2 object data access
#' @template ai-note
#' @export
#' @examples
#' s <- example_scan2(summary=TRUE)
#' mapd(s)
#' mapd(s, type="canonical")
#' mapd(list(s, s), type="canonical")
setGeneric("mapd", function(x, type=c('curve', 'canonical')) standardGeneric("mapd"))
#' @rdname mapd
setMethod("mapd", "SCAN2", function(x, type=c('curve', 'canonical')) {
    type <- match.arg(type)
    s <- summarize_mapd(x)
    if (type == 'canonical')
        setNames(s$canonical.mapd, name(x))
    else
        setNames(s$mapds, c('binsize', name(x)))
})

#' @rdname mapd
setMethod("mapd", "summary.SCAN2", function(x, type=c('curve', 'canonical')) {
    type <- match.arg(type)
    if (type == 'canonical')
        setNames(x@mapd$canonical.mapd, name(x))
    else
        setNames(x@mapd$mapds, c('binsize', name(x)))
})

#' @rdname mapd
setMethod("mapd", "list", function(x, type=c('curve', 'canonical')) {
    type <- match.arg(type)
    check_scan2_list(x)
    
    mapds <- lapply(x, mapd, type=type)
    if (type == 'curve') {
        if (!all(sapply(mapds, function(m) all(m$binsize == mapds[[1]]$binsize))))
            stop('MAPD binsizes do not match in list(mapd)')
        mapdmat <- sapply(mapds, function(m) m[[2]]) 
        colnames(mapdmat) <- sapply(x, slot, 'single.cell')
        cbind(binsize=mapds[[1]]$binsize, mapdmat)
    } else {
        unlist(mapds)
    }
})




#' GC content bias of read depth
#'
#' Returns the GC bias of a cell's read depth: the log2 correction that GC
#' normalization applied to the binned read counts, as a function of the bins'
#' GC content. A flat curve near 0 means little GC bias. [plot_gc_bias()]
#' plots it.
#'
#' The single cell's binned counts are collapsed 100-fold and GC corrected
#' (see [summarize_binned_counts()]). For each bin, the correction is
#' `log2(ratio) - log2(ratio.gcnorm)`. Bins are grouped by GC fraction
#' rounded to 0.001 and the correction is averaged in each group. A group
#' followed by a gap of 0.05 or more in GC fraction is dropped as an
#' outlier.
#'
#' For a [SCAN2][SCAN2-class] object the binned counts are collapsed,
#' corrected and segmented on the fly, which takes some time; a
#' [summary.SCAN2][summary.SCAN2-class] object stores them.
#'
#' `helper_gc_bias()` does this on a binned count table.
#'
#' @param x A [SCAN2][SCAN2-class] object, a
#'   [summary.SCAN2][summary.SCAN2-class] object, or a non-empty list whose
#'   elements are all `SCAN2` or all `summary.SCAN2` objects.
#' @param bc A binned count table with columns `GC`, `ratio` and
#'   `ratio.gcnorm`, such as `summarize_binned_counts(x)$sc`.
#' @param single.cell The single cell ID, used as the column name.
#' @return A two-column matrix: `gc` (GC fraction) and the mean log2
#'   correction (column named by the single cell ID). For a list of objects,
#'   one correction column per object.
#' @family scan2 object data access
#' @template ai-note
#' @export
#' @examples
#' s <- example_scan2(summary=TRUE)
#' head(gc_bias(s))
setGeneric("gc_bias", function(x) standardGeneric("gc_bias"))
#' @rdname gc_bias
setMethod("gc_bias", "SCAN2", function(x) {
    bc <- summarize_binned_counts(x)$sc
    helper_gc_bias(bc, single.cell=name(x))
})

#' @rdname gc_bias
setMethod("gc_bias", "summary.SCAN2", function(x) {
    helper_gc_bias(x@binned.counts$sc, single.cell=name(x))
})

# This function just inverts whatever gc_correct() did to derive
# ratio.gcnorm from ratio.
#' @rdname gc_bias
#' @export
helper_gc_bias <- function(bc, single.cell) {
    # all values of 'fit' for the same 'gc' should be identical
    ret <- bc[, .(GC, fit=log2(ratio)-log2(ratio.gcnorm))]
    # round the GC values to the 0.001 place and take the average correction
    # factor. otherwise, there is GC entry for every bin in binned.counts (bc)
    # XXX: nothing from here-down can be changed without changing binned.counts(along='gc')!
    ret <- as.matrix(ret[,.(fit=mean(fit)),by=.(gc=round(GC,3))][order(gc)])
    colnames(ret) <- c('gc', single.cell)
    # There are sometimes outlier GC bins. At this level of rounding, almost
    # every GC bin is 0.001 from the next bin, and always < 0.005 for hg19.
    # Use 10x that (=0.05) as a cutoff to remove outliers.
    ret <- ret[c(diff(ret[,'gc']), 0) < 0.05,]
    ret
}

#' @rdname gc_bias
setMethod("gc_bias", "list", function(x) {
    check_scan2_list(x)
    
    ret <- lapply(x, gc_bias)
    ret <- cbind(ret[[1]][,'gc'], do.call(cbind, lapply(ret, function(gc) gc[,2,drop=FALSE])))
    colnames(ret)[1] <- 'gc'
    ret
})



#' Binned read counts and copy number along the genome
#'
#' Returns a cell's read counts in large bins along the genome, as raw
#' counts, ratios to the mean, GC-corrected ratios or copy number estimates.
#' Use it to look for copy number changes; [plot_binned_counts()] plots it.
#'
#' The single cell's binned counts are collapsed 100-fold, GC corrected and
#' segmented (see [summarize_binned_counts()]). The SCAN2 pipeline makes 1 kb
#' input bins, so the collapsed bins are typically 100 kb. `type` picks the
#' column:
#' * `"count"`: read count in the bin.
#' * `"ratio"`: count relative to the mean.
#' * `"ratio.gcnorm"`: ratio after GC correction.
#' * `"cnv"`: the GC-corrected ratio multiplied by the cell's estimated
#'   ploidy, an approximate copy number (column
#'   `garvin.ratio.gcnorm.ploidy`, see [mimic_ginkgo()]).
#'
#' With `along="gc"` the values are instead averaged over bins of the same
#' GC fraction (rounded to 0.001), with the same outlier removal as
#' [gc_bias()].
#'
#' For a [SCAN2][SCAN2-class] object the counts are collapsed, corrected and
#' segmented on the fly, which takes some time; a
#' [summary.SCAN2][summary.SCAN2-class] object stores them.
#'
#' `helper_binned_counts()` does this on a binned count table.
#'
#' @param x A [SCAN2][SCAN2-class] object, a
#'   [summary.SCAN2][summary.SCAN2-class] object, or a non-empty list whose
#'   elements are all `SCAN2` or all `summary.SCAN2` objects.
#' @param type Which value to return: `"cnv"`, `"ratio.gcnorm"`, `"ratio"`
#'   or `"count"`.
#' @param along `"pos"` for one row per bin, or `"gc"` for one row per GC
#'   fraction.
#' @param tab A binned count table with columns `chr`, `start`, `end`, `GC`
#'   and the column for `type`, such as `summarize_binned_counts(x)$sc`.
#' @param single.cell The single cell ID, used as the column name.
#' @return A two-column matrix. With `along="pos"`: `pos`, the bin midpoint,
#'   and the value (column named by the single cell ID); row names are the
#'   chromosomes. With `along="gc"`: `gc` and the mean value. For a list of
#'   objects, one value column per object, with the first object's
#'   positions and row names.
#' @family scan2 object data access
#' @template ai-note
#' @export
#' @examples
#' s <- example_scan2(summary=TRUE)
#' head(binned_counts(s))
#' head(binned_counts(s, type="ratio", along="gc"))
setGeneric("binned_counts", function(x, type=c('cnv', 'ratio.gcnorm', 'ratio', 'count'), along=c('pos', 'gc')) standardGeneric("binned_counts"))
#' @rdname binned_counts
setMethod("binned_counts", "SCAN2", function(x, type=c('cnv', 'ratio.gcnorm', 'ratio', 'count'), along=c('pos', 'gc')) {
    helper_binned_counts(tab=summarize_binned_counts(x)$sc, type=type, along=along, single.cell=name(x))
})

#' @rdname binned_counts
setMethod("binned_counts", "summary.SCAN2", function(x, type=c('cnv', 'ratio.gcnorm', 'ratio', 'count'), along=c('pos', 'gc')) {
    helper_binned_counts(tab=x@binned.counts$sc, type=type, along=along, single.cell=name(x))
})

#' @rdname binned_counts
#' @export
helper_binned_counts <- function(tab, single.cell, type=c('cnv', 'ratio.gcnorm', 'ratio', 'count'), along=c('pos', 'gc')) {
    along <- match.arg(along)
    type <- match.arg(type)
    colname <- type
    if (type == 'cnv')
        colname <- 'garvin.ratio.gcnorm.ploidy'

    if (along == 'pos') {
        ret <- cbind(pos=as.integer((tab$start + tab$end)/2), tab[[colname]])
        rownames(ret) <- tab$chr
    } else if (along == 'gc') {
        # XXX: WARNING: below must match gc.bias()
        ret <- as.matrix(tab[,.(fit=mean(get(colname))),by=.(gc=round(GC,3))][order(gc)])
        ret <- ret[c(diff(ret[,'gc']), 0) < 0.05,]
    }
    colnames(ret) <- c(along, single.cell)
    ret
}

#' @rdname binned_counts
setMethod("binned_counts", "list", function(x, type=c('cnv', 'ratio.gcnorm', 'ratio', 'count'), along=c('pos', 'gc')) {
    along <- match.arg(along)
    check_scan2_list(x)
    
    ret <- lapply(x, binned_counts, type=type, along=along)
    rns <- rownames(ret[[1]])
    ret <- cbind(ret[[1]][,along], do.call(cbind, lapply(ret, function(bc) bc[,2,drop=FALSE])))
    colnames(ret)[1] <- along
    rownames(ret) <- rns
    ret
})



# just an accessor function, nothing computed here. see mutburden.R

#' Somatic mutation burden per genome
#'
#' Returns a cell's estimated number of somatic SNVs and indels per diploid
#' genome, computed earlier by [compute_mutburden()]. Nothing is computed
#' here.
#'
#' The estimate is the one for autosomes computed from calls in the middle
#' 50% of the depth distribution, which avoids bias from sensitivity
#' differences at very low or very high depth.
#'
#' The burden is `NA`, with a warning, when the static filter parameters used
#' are not supported for burden estimation, or, for indels, when indel calls
#' were suppressed because the cross-sample panel was too small. It is also
#' `NA` when [compute_mutburden()] could not estimate it, for example with
#' too few germline sites to estimate sensitivity.
#'
#' `helper_mutburden()` applies these checks to one row of a burden table.
#'
#' @param x A [SCAN2][SCAN2-class] object, a
#'   [summary.SCAN2][summary.SCAN2-class] object, or a non-empty list whose
#'   elements are all `SCAN2` or all `summary.SCAN2` objects.
#' @param muttype Which burden to return: `"both"`, `"snv"` or `"indel"`.
#' @param tab.one.row One row of a burden table from [compute_mutburden()],
#'   with columns `burden`, `unsupported.filters` and `reason`.
#' @param suppress A list with logical elements `suppress.all.indels` and
#'   `suppress.shared.indels`.
#' @return A numeric vector of burdens named by mutation type (`snv`,
#'   `indel`). For a list of objects, a matrix with one row per object, named
#'   by single cell ID.
#' @family scan2 object data access
#' @template ai-note
#' @export
#' @examples
#' s <- example_scan2(summary=TRUE)
#' # NA here: the small example region has too few germline sites
#' mutburden(s)
#'
#' # The helper on a toy burden row
#' helper_mutburden(data.frame(burden=123.4, unsupported.filters=FALSE, reason=""),
#'     suppress=list(suppress.all.indels=FALSE, suppress.shared.indels=FALSE),
#'     muttype="snv")
setGeneric("mutburden", function(x, muttype=c('both', 'snv', 'indel'))
    standardGeneric("mutburden"))
#' @rdname mutburden
setMethod("mutburden", "SCAN2", function(x, muttype=c('both', 'snv', 'indel')) {
    muttype <- match.arg(muttype)
    if (muttype == 'both')
        muttype <- c('snv', 'indel')

    sapply(muttype, function(mt) {
        # We use the middle 50% of the depth distribution to avoid biasing
        # the mutation burden by sensitivity differences in very low or very high
        # depth regions. Row 2 corresponds to the middle 50%; row 1 is the bottom
        # 25% and row 3 is the top 25%.
        helper_mutburden(tab.one.row=x@mutburden[[mt]]$autosomal[2,,drop=FALSE],
            suppress=x@call.mutations[c('suppress.shared.indels', 'suppress.all.indels')],
            muttype=mt)
    })
})

#' @rdname mutburden
setMethod("mutburden", "summary.SCAN2", function(x, muttype=c('both', 'snv', 'indel')) {
    muttype <- match.arg(muttype)
    if (muttype == 'both')
        muttype <- c('snv', 'indel')

    mb <- x@call.mutations.and.mutburden$mutburden
    sapply(muttype, function(mt) {
        helper_mutburden(tab.one.row=mb[[mt]]$autosomal[2,,drop=FALSE],
            suppress=x@call.mutations.and.mutburden[c('suppress.shared.indels', 'suppress.all.indels')],
            muttype=mt)
    })
})

#' @rdname mutburden
setMethod("mutburden", "list", function(x, muttype=c('both', 'snv', 'indel')) {
    check_scan2_list(x)
    
    ret <- do.call(rbind, lapply(x, mutburden, muttype=muttype))
    rownames(ret) <- name(x)
    ret
})

#' @rdname mutburden
#' @export
helper_mutburden <- function(tab.one.row, suppress, muttype) {
    ret <- tab.one.row$burden

    if (tab.one.row$unsupported.filters) {
        warning(paste('unsupported static.filter.params were used, invalidating mutburden estimation:',
            tab.one.row$reason))
        ret <- NA
    }
    if (muttype == 'indel' && (suppress$suppress.all.indels || suppress$suppress.shared.indels)) {
        warning("indel mutation burden estimates ARE NOT VALID (cross-sample panel insufficiency)!")
        ret <- NA
    }
    ret
}


# Identify runs of passing sSNVs as sMNVs.
# Power here is likely low, though directly adjacent bases likely have very
# similar statistics, so are likely to be passed together more than independent
# sites.
# XXX: real MNV calling would require inspecting reads to ensure the adjacent
# SNVs are on the same haplotype.
#   * Sentieon does not output any read-backed phasing info by default. The
#     --phasing option is only respected in GVCF mode.
#   * A reasonable work around is to require close to equal alt and ref read
#     support. (current strategy)
#       * For MNVs of length > 2, rather than inspect read diffs between all
#         pairs (e.g., base 1 vs. base 2, base 1 vs. base 3, base 2 vs. base 3,
#         etc.), use the maximum difference.

#' Multi-nucleotide variants from adjacent SNV calls
#'
#' Finds runs of SNV calls at adjacent positions and reports each run as one
#' multi-nucleotide variant (MNV), or a dinucleotide variant (DNV) when it is
#' 2 bp long. Adjacent bases have similar statistics, so they are likely to
#' be called together.
#'
#' This is a crude MNV caller. A real one would check that the SNVs are on
#' the same reads (the same haplotype). Instead, the SNVs in a run must have
#' similar read support: the range of their alt read counts and the range of
#' their ref read counts must both be at most `max.read.diff`. Each MNV row
#' keeps the statistics of the run's first SNV, with `refnt` and `altnt`
#' joined, `muttype` set to `"mnv"` or `"dnv"` and `mutsig` set to
#' `"REF>ALT"`.
#'
#' `mnv()` uses the VAF-based SNV calls ([passing()]); for a list of
#' objects, each object is processed separately and the results stacked.
#' `helper_mnv()` works on any table of SNVs, for example calls from several
#' cells. `helper_combine_mnv()` replaces the SNVs that form an MNV in a
#' table of calls by the MNV rows, keeping indels and other SNVs; it is used
#' by `passing(combine.mnv=TRUE)`.
#'
#' @param x A [SCAN2][SCAN2-class] object, a
#'   [summary.SCAN2][summary.SCAN2-class] object, or a non-empty list whose
#'   elements are all `SCAN2` or all `summary.SCAN2` objects.
#' @param max.read.diff Maximum range of alt read counts, and of ref read
#'   counts, among the SNVs of one MNV.
#' @param tab A data.table of calls with columns `chr`, `pos`, `refnt`,
#'   `altnt`, `muttype`, `mutsig`, `scalt` and `scref`. For
#'   `helper_mnv()`, SNVs only, sorted by position.
#' @param return.rowids If `TRUE`, also return the rows of `tab` that were
#'   merged into MNVs.
#' @param nearest.by.sample If `TRUE`, only SNVs of the same sample can form
#'   an MNV. By default `TRUE` when `tab` has a `sample` column.
#' @return For `mnv()` and `helper_mnv()`, a data.table with one row per MNV
#'   and the columns of `tab`; 0 rows if there are none. With
#'   `return.rowids=TRUE`, a list with elements `rowids` (row numbers of
#'   `tab` merged into MNVs) and `tab` (the MNV table). For
#'   `helper_combine_mnv()`, `tab` with merged SNVs replaced by MNV rows,
#'   sorted by position.
#' @order 1
#' @family scan2 object data access
#' @template ai-note
#' @export
#' @examples
#' s <- example_scan2(summary=TRUE)
#' print(mnv(s))   # no calls in the small example region
#'
#' # The helpers on a toy table of SNV calls: two adjacent pairs
#' calls <- data.table::data.table(chr=c("1", "1", "1", "2", "2"),
#'     pos=c(100L, 101L, 500L, 100L, 101L),
#'     refnt=c("A", "C", "T", "C", "G"), altnt=c("G", "T", "C", "A", "T"),
#'     muttype="snv", mutsig=NA_character_,
#'     scalt=c(5L, 5L, 4L, 7L, 7L), scref=c(5L, 6L, 6L, 3L, 3L))
#' print(helper_mnv(calls))
#' helper_combine_mnv(calls)
setGeneric("mnv", function(x, max.read.diff=2) standardGeneric("mnv"))
#' @rdname mnv
setMethod("mnv", "SCAN2", function(x, max.read.diff=2) {
    helper_mnv(passing(x, muttype='snv', combine.mnv=FALSE))
})

#' @rdname mnv
setMethod("mnv", "summary.SCAN2", function(x, max.read.diff=2) {
    helper_mnv(passing(x, muttype='snv', combine.mnv=FALSE))
})

#' @rdname mnv
setMethod("mnv", "list", function(x, max.read.diff=2) {
    check_scan2_list(x)
    
    # must be applied to each sample separately unless we can guarantee
    # that passing(.) will ALWAYS be sample-sorted. easier to just apply
    # separately.
    rbindlist(lapply(x, function(s) helper_mnv(passing(s, muttype='snv', combine.mnv=FALSE))))
})


# nearest.by.sample: Try for a sane default: when applied to multi-sample tables
#   internally (e.g., passing(list) or data(list)), helper_mnv() is called on each
#   sample individually, so compute_nearest(by.sample=TRUE) is fine. But if a user
#   calls helper_mnv() on their own list of mutations, the list could already be
#   multi-sample. Automate this by detecting a column named 'sample'.
#' @rdname mnv
#' @export
helper_mnv <- function(tab, max.read.diff=2, return.rowids=FALSE, nearest.by.sample='sample' %in% colnames(tab)) {
    # Is the distance to the nearest called SNV exactly 1? abs(diff(.)) addresses chromosome boundaries.
    #ret <- copy(tab)[, c('rowid', 'mnv') := list(1:.N, pmin(c(Inf,abs(diff(pos))), c(abs(diff(pos)),Inf))==1)]
    # As `mnv` switches from FALSE to TRUE, increment the ID counter.  Since there are two switches
    # per MNV (F->T, then T->F), naive incrementation would assign only odd IDs.
    # c(FALSE, mnv) - start the process outside of an MNV (FALSE) so that if
    #   the first row in tab is an MNV, it is detected.
    #ret <- ret[, mnv.id := ifelse(mnv, (cumsum(abs(diff(c(FALSE, mnv))))+1)/2, 0)][mnv.id > 0][, mnv := NULL]

    # Above strategy fails if two MNVs, which may be far apart in genomic coordinates, are
    # in adjacent rows because there is no T->F transition between the two. E.g., in the
    # following case one mnv.id would be assigned to all 4 rows.
    #       chr      pos  refnt  altnt
    #    <char>    <int> <char> <char>
    # 1:   chr9 63782001      A      G
    # 2:   chr9 63782002      C      A
    # 3:   chr9 63782176      C      T
    # 4:   chr9 63782177      C      G

    # New method:
    #  1. efficiently calculate distance to nearest mutation with compute_nearest()
    #  2. only consider sites with nearest=1 (note: nearest is bidirectional)
    #  3. detect boundaries between MNVs by finding where the distance between pos(mut_i)
    #     and the next row pos(mut_i+1) > 1 (note: this is unidirectional)
    ret <- copy(tab)[, rowid := seq_len(.N)]

    compute_nearest(ret, by.sample=nearest.by.sample)     # assigns 'nearest' by reference
    ret[nearest == 1, mnv.id := cumsum(c(diff(pos), Inf) == 1)]
    ret <- ret[!is.na(mnv.id)]
    ret[, nearest := NULL]
    rowids <- c()

    if (nrow(ret) > 0) {
        # It's faster to compute this twice than to try to stuff the rowids into strings and
        # then parse them out later.
        if (return.rowids) {
            rowids <- ret[, .(altd=diff(range(scalt)), refd=diff(range(scref)), rowid), by=mnv.id]
            rowids <- rowids[altd <= max.read.diff & refd <= max.read.diff, rowid]
        }
    
        # current imperfect strategy: just use the statistics of the first SNV
        ret <- ret[, c(.SD[1,],
            new.refnt=paste(refnt, collapse=''),
            new.altnt=paste(altnt, collapse=''),
            altd=diff(range(scalt)), refd=diff(range(scref))),
            by=mnv.id]
    
        ret <- ret[altd <= max.read.diff & refd <= max.read.diff]
        ret[, c('refnt', 'altnt', 'muttype', 'mutsig') := list(new.refnt, new.altnt, 'mnv', paste0(new.refnt, '>', new.altnt))]
        # special case of MNV with length 2: call it a DBS. really annoying to have to
        # constantly do this manually.
        ret[muttype == 'mnv' & nchar(altnt) == 2 & nchar(refnt) == 2, muttype := 'dnv']
        ret[, c('new.refnt', 'new.altnt', 'refd', 'altd', 'mnv.id', 'rowid') := list(NULL, NULL, NULL, NULL, NULL, NULL)]
    } else {
        # get rid of the columns so the 0-row table can be joined transparently
        ret[, c('rowid', 'mnv.id') := list(NULL, NULL)]
    }
    
    if (return.rowids)
        list(rowids=rowids, tab=ret)
    else
        ret
}


# this might not fit in "accessors.R" since it isn't really about accessing data
# but rather computing summarizations

#' Calling statistics: sensitivity, analyzable genome and estimated FDR
#'
#' Summarizes a cell's mutation calls: sequencing depth, sensitivity,
#' analyzable base pairs, number of calls and an estimate of false positives
#' and FDR for SNVs, indels and DNVs. Use it to report calling quality across
#' cells.
#'
#' Only [summary.SCAN2][summary.SCAN2-class] objects are supported; a full
#' [SCAN2][SCAN2-class] object is an error.
#'
#' * `sequencing.depth`: mean single cell depth from [mean_coverage()].
#' * `sens`: the fraction of resampled germline training sites that pass
#'   calling at the selected target FDR and static filter parameters.
#' * `analyzable.basepairs` and `fraction.genome.analyzable`: from
#'   [analyzable_basepairs()], the latter relative to the bulk accessible
#'   base pairs.
#' * `calls`: number of VAF-based calls in `pdata` for this cell.
#' * `fps`: expected false positives, the analyzable megabases times a false
#'   positive rate per megabase, at most the number of calls. The default
#'   rates were estimated in Luquette et al. (2022) from synthetic data with
#'   known spike-in mutations.
#' * `fdr`: `fps / calls`, or 0 with no calls.
#'
#' DNVs reuse the SNV values for analyzable base pairs, `fps` and `fdr`;
#' their sensitivity is `NA`.
#'
#' `helper_callstats()` computes the table for one summary object.
#'
#' @param x A [summary.SCAN2][summary.SCAN2-class] object, or a non-empty
#'   list of them.
#' @param pdata A table of calls with columns `sample`, `muttype` and
#'   `pass`, by default `passing(x)`. Rows for other cells are ignored.
#' @param fpr.per.mb.snv,fpr.per.mb.indel False positive SNV and indel calls
#'   per million analyzable base pairs.
#' @return A long data.table with columns `sample`, `muttype` (`NA` for
#'   `sequencing.depth`), `variable` and `value`. For a list of objects, the
#'   rows of all objects.
#' @family scan2 object data access
#' @template ai-note
#' @export
#' @examples
#' s <- example_scan2(summary=TRUE)
#' callstats(s)
setGeneric("callstats", function(x, pdata=passing(x)) standardGeneric("callstats"))
#' @rdname callstats
setMethod("callstats", "SCAN2", function(x, pdata=passing(x)) {
    stop('not implemented for full SCAN2 objects, please use a summary object instead')
})

#' @rdname callstats
setMethod("callstats", "summary.SCAN2", function(x, pdata=passing(x)) {
    helper_callstats(x, pdata)
})

#' @rdname callstats
setMethod("callstats", "list", function(x, pdata=passing(x)) {
    check_scan2_list(x)

    rbindlist(lapply(x, function(s) helper_callstats(x=s, pdata=pdata)))
})

#' @rdname callstats
#' @export
helper_callstats <- function(x, pdata=passing(x),
    # These false positive rates were derived in Luquette et al, Nat Genet 2022
    # from synthetic data with known spike-in somatic mutations at various rates.
    # FPRs in false calls per million analyzable basepairs.
    fpr.per.mb.snv=0.01313788,
    fpr.per.mb.indel=0.0007298824)
{
    this.sample <- name(x)
    abp <- analyzable_basepairs(x)

    # pre-computed sensitivities on all resampled training sites
    sfp <- x@static.filters$params$snv
    snv.sens <- x@call.mutations.and.mutburden$metrics[muttype == 'snv' & min.sc.dp == sfp$min.sc.dp & max.bulk.alt == sfp$max.bulk.alt & target.fdr == target_fdr(x), n.resampled.training.pass/total.resampled]

    sfp <- x@static.filters$params$indel
    indel.sens <- x@call.mutations.and.mutburden$metrics[muttype == 'indel' & min.sc.dp == sfp$min.sc.dp & max.bulk.alt == sfp$max.bulk.alt & target.fdr == target_fdr(x), n.resampled.training.pass/total.resampled]

    this.pdata <- pdata[sample == this.sample]
    snv.calls <- 0
    if (nrow(this.pdata[muttype=='snv']) > 0)
        snv.calls <- this.pdata[muttype=='snv', sum(pass)]
    snv.fps <- min(snv.calls, abp['snv']/1e6 * fpr.per.mb.snv)
    snv.fdr <- ifelse(snv.calls == 0, 0, snv.fps/snv.calls)

    indel.calls <- 0
    if (nrow(this.pdata[muttype=='indel']) > 0)
        indel.calls <- this.pdata[muttype=='indel', sum(pass)]
    indel.fps <- min(indel.calls, abp['indel']/1e6 * fpr.per.mb.indel)
    indel.fdr <- ifelse(indel.calls == 0, 0, indel.fps/indel.calls)

    dnv.calls <- 0
    if (nrow(this.pdata[muttype=='dnv']) > 0)
        dnv.calls <- this.pdata[muttype=='dnv', sum(pass)]

    rbind(
        melt(data.table(sample=this.sample, muttype=NA, sequencing.depth=mean_coverage(x)[1]), id.vars=1:2),
        melt(data.table(sample=this.sample,
            muttype=c('snv', 'indel', 'dnv'),
            sens=c(snv.sens, indel.sens, NA),
            # as.numeric(.) several times below: melt will warn (and do this anyway) otherwise
            analyzable.basepairs=as.numeric(abp[c('snv', 'indel', 'snv')]),
            fraction.genome.analyzable=as.numeric(abp[c('snv', 'indel', 'snv')]/abp['bulk.accessible']),
            calls=as.numeric(c(snv.calls, indel.calls, dnv.calls)),
            fps=c(snv.fps, indel.fps, snv.fps),
            fdr=c(snv.fdr, indel.fdr, snv.fdr)), id.vars=1:2)
    )
}
