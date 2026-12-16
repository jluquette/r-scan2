#' Change static filter parameters and redo the later steps
#'
#' Changes static filter parameters (such as the minimum single cell depth)
#' of an analyzed [SCAN2][SCAN2-class] object and recomputes everything that
#' depends on them, in minutes rather than rerunning SCAN2. Use it to
#' explore the effect of a parameter; [vary_static_filter_param()] does
#' this over a range of values.
#'
#' Filtering the final calls with stricter cutoffs is not equivalent:
#' SCAN2's FDR heuristic estimates the fraction of true mutations among the
#' candidate sites, so changing the candidates changes every FDR. This
#' function therefore re-annotates somatic candidates, recomputes the static
#' filters, and, for each step already run, redoes FDR priors
#' ([compute_fdr_prior_data()]), per-site FDR ([compute_fdr()]), calling
#' ([call_mutations()], at its default `target.fdr` of 0.01) and the
#' mutation burden ([compute_mutburden()]). Signature rescue calls
#' (`rescue` set to `NA`) and spatial sensitivity results are discarded, not
#' recomputed. Each step uses the mode recorded in the object unless
#' overridden. To change only the target FDR, use [call_mutations()]
#' instead, which is much faster.
#'
#' The `gatk` table is modified by reference, so the original object
#' changes too; pass a copy (`data.table::copy(x)`) to keep it.
#'
#' @param object A [SCAN2][SCAN2-class] object.
#' @param fdr.prior.mode,fdr.mode,compute.static.filters.mode Mode
#'   (`"new"` or `"legacy"`) for that step; if missing, the mode recorded in
#'   the object.
#' @param new.params A list with elements `snv` and/or `indel`, each a named
#'   list of new values for existing static filter parameters, e.g.
#'   `list(snv=list(min.sc.dp=8), indel=list())`. Unknown parameter names
#'   are set anyway, with a warning.
#' @param quiet 0: print all messages; 1: only this function's messages;
#'   2: none.
#' @return The updated [SCAN2][SCAN2-class] object. An error if `new.params`
#'   has elements other than `snv` and `indel`.
#' @family scan2 objects: building and pipeline steps
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' y <- update_static_filter_params(data.table::copy(x),
#'     new.params=list(snv=list(min.sc.dp=8), indel=list()), quiet=1)
#' y@static.filter.params$snv$min.sc.dp
#' x@static.filter.params$snv$min.sc.dp   # unchanged
setGeneric("update_static_filter_params", function(object, fdr.prior.mode, fdr.mode, compute.static.filters.mode, new.params=list(snv=list(), indel=list()), quiet=0)
    standardGeneric("update_static_filter_params"))
#' @rdname update_static_filter_params
setMethod("update_static_filter_params", "SCAN2", function(object, fdr.prior.mode, fdr.mode, compute.static.filters.mode, new.params=list(snv=list(), indel=list()), quiet=0) {
    # It is important to understand that simply filtering the callset using different
    # hard cutoff parameters (e.g., min.sc.dp, which increases the minimum sequencing
    # depth in the single cell required for calling) is invalid.  This is because
    # SCAN2's false discovery rate heuristic, which tries to estimate how many true
    # mutations exist in the candidate set before calling, depends itself on what
    # candidate sites are in the set.
    #
    # N.B. if you want to update target.fdr, this is not the function you are looking
    #      for. target.fdr can be updated without the cumbersome recalculation of FDR
    #      priors/FDR rates. Use call.mutations().
    #
    # `quiet`:
    #   0 - report all messages (this function and called functions)
    #   1 - report only messages from this function, suppress messages from called functions
    #       (fcontrol is particularly noisy)
    if (!all(names(new.params) %in% c('snv', 'indel')))
        stop('new.params must be a list containing at least one list named "snv" or "indel"')

    for (mt in c('snv', 'indel')) {
        sfp <- object@static.filter.params[[mt]]
        new <- new.params[[mt]]
        for (p in names(new)) {
            new.val <- new[[p]]
            old.val <- "MISSING"
            if (p %in% names(sfp)) {
                old.val <- sfp[[p]]
            } else {
                warning(paste0("(muttype=",mt,"): updating unrecognized parameter ", p, ", please ensure the parameter is spelled properly"))
            }
            if (quiet < 2) cat(paste0("    (",mt,") updating ", p, ": ", old.val, " -> ", new.val, '\n'))
            object@static.filter.params[[mt]][[p]] <- new.val
        }
    }

    # Update somatic candidate loci and recompute static filters
    sfp <- object@static.filter.params
    annotate_gatk_candidate_loci(object@gatk,
        snv.min.bulk.dp=sfp$snv$min.bulk.dp,
        snv.max.bulk.alt=sfp$snv$max.bulk.alt,
        snv.max.bulk.af=sfp$snv$max.bulk.af,
        snv.max.bulk.binom.prob=sfp$snv$max.bulk.binom.prob,
        indel.min.bulk.dp=sfp$indel$min.bulk.dp,
        indel.max.bulk.alt=sfp$indel$max.bulk.alt,
        indel.max.bulk.af=sfp$indel$max.bulk.af,
        indel.max.bulk.binom.prob=sfp$indel$max.bulk.binom.prob)
    object <- compute_static_filters(object,
        mode=ifelse(missing(compute.static.filters.mode), object@static.filter.params$mode, compute.static.filters.mode))

    if (!is.null(slot(object, 'fdr.prior.data'))) {
        if (quiet < 2) cat("    voiding N_T/N_A FDR prior calculations\n")
        old.mode <- object@fdr.prior.data$mode
        object@fdr.prior.data <- NULL
        object@gatk[, nt := NA]
        object@gatk[, na := NA]
        object <- compute_fdr_prior_data(object,
            mode=ifelse(missing(fdr.prior.mode), old.mode, fdr.prior.mode),
            quiet=quiet > 0)
    }
    if (!is.null(slot(object, 'fdr'))) {
        if (quiet < 2) cat("    voiding per-locus FDR calculations\n")
        old.mode <- object@fdr$mode
        object@fdr <- NULL
        object@gatk[, lysis.fdr := NA]
        object@gatk[, mda.fdr := NA]
        object <- compute_fdr(object,
            mode=ifelse(missing(fdr.mode), old.mode, fdr.mode),
            quiet=quiet > 0)
    }
    if (!is.null(slot(object, 'call.mutations'))) {
        if (quiet < 2) cat("    recalling all mutations\n")
        object@gatk[, pass := NA]
        object@gatk[, training.pass := NA]
        object <- call_mutations(object)
    }
    if (!is.null(slot(object, 'mutburden'))) {
        if (quiet < 2) cat("    recalling all mutations\n")
        object@mutburden <- NULL
        object <- compute_mutburden(object)
    }
    if (!is.null(slot(object, 'mutsig.rescue'))) {
        if (quiet < 2) cat("    voiding mutation signature-based rescue calls\n")
        object@mutsig.rescue <- NULL
        object@gatk[, rescue := NA]
    }
    if (!is.null(slot(object, 'spatial.sensitivity'))) {
        if (quiet < 2) cat("    voiding spatial sensitivity estimates\n")
        object@spatial.sensitivity <- NULL
    }

    object 
})


#' Call counts and burden of a parameter setting
#'
#' Small summaries of a [SCAN2][SCAN2-class] object's calls, tagged with the
#' value of a parameter, for parameter sweeps. `vary_get_metrics()` reports
#' the number of calls and the mutation burden; `vary_get_calls()` lists the
#' calls as row numbers of the `gatk` table, which takes far less memory
#' than the rows themselves.
#'
#' @param object A [SCAN2][SCAN2-class] object with called mutations and a
#'   mutation burden.
#' @param param.name Name of the parameter, used as the first column name.
#' @param param.value Value of the parameter, stored in that column.
#' @return A [data.table::data.table]. `vary_get_metrics()`: one row each
#'   for SNVs and indels, with `n.pass`, `n.resampled.training.pass`,
#'   `total.resampled` and the middle (second) row of the autosomal mutation
#'   burden table, plus that row of each sex chromosome table with the
#'   chromosome name appended to the column names. `vary_get_calls()`:
#'   column `gatk.idx`, the row numbers of passing sites in `object@gatk`;
#'   with no calls, a single row with `gatk.idx = NA`.
#' @family parameter sweeps
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' vary_get_metrics(x, "target.fdr", 0.01)
#' vary_get_calls(x, "target.fdr", 0.01)
vary_get_metrics <- function(object, param.name, param.value) {
    snv.total.resampled <- object@gatk[, sum(muttype == 'snv' & resampled.training.site == TRUE, na.rm=TRUE)]
    indel.total.resampled <- object@gatk[, sum(muttype == 'indel' & resampled.training.site == TRUE, na.rm=TRUE)]

    cm <- object@call.mutations
    mb <- object@mutburden

    sex.cols <- do.call(cbind, lapply(seq_along(mb$snv$sex), function(i) {
        tab <- mb$snv$sex[[i]]
        colnames(tab) <- paste(colnames(tab), names(mb$snv$sex)[i], sep='.')
        tab[2,,drop=FALSE]
    }))
    snv.tab <- cbind(data.table(muttype='snv',
        n.pass=cm$snv.pass,
        n.resampled.training.pass=cm$snv.resampled.training.pass,
        total.resampled=snv.total.resampled),
        as.data.table(mb$snv$autosomal[2,,drop=FALSE]),
        sex.cols)

    sex.cols <- do.call(cbind, lapply(seq_along(mb$indel$sex), function(i) {
        tab <- mb$indel$sex[[i]]
        colnames(tab) <- paste(colnames(tab), names(mb$indel$sex)[i], sep='.')
        tab[2,,drop=FALSE]
    }))
    indel.tab <- cbind(data.table(muttype='indel',
        n.pass=cm$indel.pass,
        n.resampled.training.pass=cm$indel.resampled.training.pass,
        total.resampled=indel.total.resampled),
        as.data.table(mb$indel$autosomal[2,,drop=FALSE]),
        sex.cols)

    ret <- rbind(snv.tab, indel.tab)
    # not sure how to set name programatically, so create a table and update the name
    cbind(setnames(data.table(x=param.value), old='x', new=param.name), ret)
}


#' @rdname vary_get_metrics
#' @export
vary_get_calls <- function(object, param.name, param.value) {
    # The gatk table is very wide, so even saving a few thousand rows requires
    # ~100kb of memory.
    ret <- data.table(gatk.idx=which(object@gatk$pass))
    # not sure how to set name programatically, so create a table and update the name
    cbind(setnames(data.table(x=param.value), old='x', new=param.name), ret)
}


#' Sweep a static filter parameter
#'
#' Recomputes the calls and mutation burden of a [SCAN2][SCAN2-class] object
#' for each value of one static filter parameter (applied to both SNVs and
#' indels) and collects the results. Use it to see how a parameter affects
#' the call set.
#'
#' For each value, [update_static_filter_params()] is run and the results
#' are summarized with [vary_get_metrics()] and [vary_get_calls()]. Sweeps of
#' several parameters can be nested with `inner.function`: a function
#' `function(object, new.params)` that returns `list(metrics, calls)`, e.g.
#' another `vary_static_filter_param()` call, or [vary_target_fdr()]. Only
#' the innermost call should update the object; the parameter values of
#' outer loops are passed down in `new.params` and added as columns
#' automatically. This works for a few parameters but does not scale well.
#'
#' @param object A [SCAN2][SCAN2-class] object.
#' @param param.name Name of the static filter parameter, e.g.
#'   `"min.sc.dp"`.
#' @param param.values Values to try.
#' @param new.params Named list of parameter values set by outer loops.
#' @param make.copy If `TRUE`, copy the object before changing it.
#' @param progress If `TRUE`, report progress with progressr.
#' @param inner.function `NULL`, or a function for a nested sweep, see
#'   Details.
#' @return A list of two [data.table::data.table]s, `metrics` and `calls`,
#'   with the results for all values stacked (see [vary_get_metrics()]).
#' @family parameter sweeps
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' # copy() so that the example object is not modified
#' v <- vary_static_filter_param(data.table::copy(x), "min.sc.dp", c(6, 10),
#'     progress=FALSE)
#' v$metrics[, .(min.sc.dp, muttype, n.pass)]
vary_static_filter_param <- function(object, param.name, param.values, new.params=list(),
    make.copy=TRUE, progress=TRUE, inner.function=NULL)
{
    # Help the user understand how varying one of the static filter parameters
    # affects the callset.  This is distinct from changing --target.fdr, another
    # important parameter, because changing static.filter.params affects the set
    # of candidate sites used for the false discovery rate control heuristic.
    #
    # There is a tiny bit of scalability here enabled by `inner.function`, but it
    # quickly becomes unmanageable for a large number of parameters.  This should
    # really be redesigned, but works OK for the few parameters we profile by
    # default.
    #
    #       When varying more than one parameter, it is faster for the caller to
    #       create an object rather than always copying in each nested vary.param call.
    object.copy <- object
    if (make.copy)
        object.copy <- copy(object)

    do_work <- function(param.value) {
        # add the new param to the list of params that may have been built up by
        # previous calls to this function.
        new.params <- c(new.params, setNames(list(param.value), param.name))

        if (is.null(inner.function)) {
            object <- update_static_filter_params(object=object,
                  new.params=list(snv=new.params, indel=new.params))
            ret <- list(metrics=vary_get_metrics(object, param.name, new.params[[param.name]]),
                calls=vary_get_calls(object, param.name, new.params[[param.name]]))
        } else {
            ret <- inner.function(object.copy, new.params=new.params)

            # record new param.name=param.value in results
            ret$metrics <- cbind(setnames(data.table(x=param.value), old='x', new=param.name),
                ret$metrics)
            ret$calls <- cbind(setnames(data.table(x=param.value), old='x', new=param.name),
                ret$calls)
        }
        if (progress) p(amount=1)
        ret
    }

    if (progress) {
        p <- progressr::progressor(along=seq_along(param.values))
        progressr::with_progress({
            changing.param <- lapply(param.values, do_work)
        })
    } else {
        changing.param <- lapply(param.values, do_work)
    }

    list(metrics=rbindlist(lapply(changing.param, `[[`, 'metrics')),
         calls=rbindlist(lapply(changing.param, `[[`, 'calls')))
}


#' Sweep the target FDR
#'
#' Recalls mutations and recomputes the mutation burden of a
#' [SCAN2][SCAN2-class] object at several target FDRs and collects the
#' results. Use it to see how `--target-fdr` would change the calls and
#' burden. Only the summaries are kept, since storing a full object per
#' value is not feasible.
#'
#' Unlike static filter parameters, the target FDR does not change the FDR
#' estimates. The results are those of [call_mutations()] followed by
#' [compute_mutburden()] at each target FDR, but the work that does not
#' depend on the target FDR is done once: the sites that can pass are
#' sorted by their larger FDR, so the calls at each target FDR are a prefix
#' of that order. The target FDR used for the object is always included.
#' The object is not changed.
#'
#' @param object A [SCAN2][SCAN2-class] object with called mutations.
#' @param target.fdrs Target FDRs to try.
#' @param selected.target.fdr The object's own target FDR, added to
#'   `target.fdrs`.
#' @param make.copy Ignored; kept for compatibility. The object is never
#'   changed.
#' @param progress If `TRUE`, report progress with progressr.
#' @return A list of two [data.table::data.table]s, `metrics` and `calls`,
#'   with one block per target FDR (in increasing order) and a first column
#'   `target.fdr` (see [vary_get_metrics()]).
#' @family parameter sweeps
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' v <- vary_target_fdr(x, target.fdrs=c(0.05, 0.1), progress=FALSE)
#' v$metrics[, .(target.fdr, muttype, n.pass, burden)]
vary_target_fdr <- function(object, target.fdrs, selected.target.fdr=object@call.mutations$target.fdr, make.copy=TRUE, progress=TRUE) {
    target.fdrs <- unique(sort(c(selected.target.fdr, target.fdrs)))
    check_slots(object, c('gatk', 'static.filter.params', 'mut.models',
                          'excess.cigar.scores', 'fdr.prior.data', 'fdr', 'depth.profile'))
    # make.copy is kept for compatibility: the object is never changed.

    # call_mutations() at target FDR t sets, for every site,
    #     pass = <filters> & lysis.fdr <= t & mda.fdr <= t
    # and for training sites
    #     training.pass = <training filters> & lysis.fdr <= t & mda.fdr <= t
    # where the filters do not depend on t. compute_mutburden() then takes
    # the sites with pass == TRUE and the resampled training sites with their
    # training.pass. So everything except those two comparisons is worked
    # out once here (with compute_mutburden_prep(), the germline depth part
    # of compute_mutburden_helper()); for each t, compute_mutburden_finish()
    # gets the same counts and does the same arithmetic as compute_mutburden().
    g <- object@gatk
    suppress.shared.indels <- max(g$unique.donors, na.rm=TRUE) == 1
    suppress.all.indels <- max(g$unique.cells, na.rm=TRUE) <= 2

    # Somatic sites that pass at some t: the filters TRUE and both FDRs
    # numbers (a comparison with NA is NA, never TRUE). Such a site passes at
    # t iff max(lysis.fdr, mda.fdr) <= t.
    filt <- g[, somatic.candidate & static.filter == TRUE &
        (muttype == 'snv' | (!suppress.all.indels & (!suppress.shared.indels | unique.cells == 1)))]
    cand <- which(filt %in% TRUE & !is.na(g$lysis.fdr) & !is.na(g$mda.fdr))
    cand.fdr <- pmax(g$lysis.fdr[cand], g$mda.fdr[cand])
    cand <- cand[order(cand.fdr)]   # sorted by FDR, ties in table order
    cand.fdr <- sort(cand.fdr)
    som <- g[cand, .(chr, muttype, dp, bulk.dp)]

    # Resampled training sites, with the parts of training.pass that do not
    # depend on t. call_mutations() sets training.pass only on training
    # sites; a resampled site that is not one would keep an older value.
    rs <- which(g$resampled.training.site %in% TRUE)
    if (!all(g$training.site[rs] %in% TRUE))
        return(vary_target_fdr_r(object, target.fdrs=target.fdrs, selected.target.fdr=selected.target.fdr,
            make.copy=make.copy, progress=progress))
    germ <- g[rs, .(chr, muttype, dp, bulk.dp, lysis.fdr, mda.fdr,
        tfilt=(cigar.id.test & cigar.hs.test & dp.test & abc.test & min.sc.alt.test))]

    autosome.names <- get_autosomes(object)
    sex.chrom.names <- get_sex_chroms(object)
    dna.content.gbp <- get_gbp_by_genome(object)
    sex.copy.number <- ifelse(object@sex == 'male', 1, 2)
    muttypes <- c('snv', 'indel')
    # Per mutation type, the autosomes and each sex chromosome: the germline
    # sites and the target-FDR-independent part of compute_mutburden_helper()
    groups <- unlist(lapply(muttypes, function(mt) {
        sfp <- object@static.filter.params[[mt]]
        c(list(list(mt=mt, where='autosomal', germ=which(germ$chr %in% autosome.names & germ$muttype == mt),
                som=function(passing) passing$chr %in% autosome.names & passing$muttype == mt,
                sfp=sfp, dptab=object@depth.profile$dptab, copy.number=2, dna.content.gbp=dna.content.gbp)),
          lapply(sex.chrom.names, function(sex.chrom)
            list(mt=mt, where=sex.chrom, germ=which(germ$chr == sex.chrom & germ$muttype == mt),
                som=function(passing) passing$chr == sex.chrom & passing$muttype == mt,
                sfp=sfp, dptab=object@depth.profile$dptabs.sex[[sex.chrom]], copy.number=sex.copy.number,
                dna.content.gbp=sex.copy.number * seqlengths(object@genome.seqinfo[sex.chrom])/1e9)))
    }), recursive=FALSE)
    for (i in seq_along(groups))
        groups[[i]]$prep <- compute_mutburden_prep(germline.dp=germ$dp[groups[[i]]$germ],
            germline.bulk.dp=germ$bulk.dp[groups[[i]]$germ], sfp=groups[[i]]$sfp, dptab=groups[[i]]$dptab)

    one_fdr <- function(target.fdr) {
        n.som <- findInterval(target.fdr, cand.fdr)   # cand.fdr <= target.fdr
        passing <- som[seq_len(n.som)]
        tp <- germ$tfilt & germ$lysis.fdr <= target.fdr & germ$mda.fdr <= target.fdr

        # compute_mutburden(), in its order (each mutation type: autosomes,
        # then each sex chromosome)
        burdens <- lapply(groups, function(gr) {
            sel <- gr$som(passing)
            compute_mutburden_finish(prep=gr$prep, somatic.dp=passing$dp[sel], somatic.pass=rep(TRUE, sum(sel)),
                training.pass=tp[gr$germ], sfp=gr$sfp, copy.number=gr$copy.number,
                dna.content.gbp=gr$dna.content.gbp)
        })
        where <- vapply(groups, `[[`, '', 'where')
        mts <- vapply(groups, `[[`, '', 'mt')

        x <- object
        x@call.mutations <- list(
            snv.pass=sum(passing$muttype == 'snv'),
            snv.resampled.training.pass=sum(germ$muttype == 'snv' & tp == TRUE, na.rm=TRUE),
            indel.pass=sum(passing$muttype == 'indel'),
            indel.resampled.training.pass=sum(germ$muttype == 'indel' & tp == TRUE, na.rm=TRUE),
            target.fdr=target.fdr,
            suppress.shared.indels=suppress.shared.indels,
            suppress.all.indels=suppress.all.indels)
        x@mutburden <- setNames(lapply(muttypes, function(mt) {
            list(pre.genotyping.burden=object@fdr.prior.data[[mt]]$burden[2],
                autosome.chroms=autosome.names,
                autosomal=burdens[[which(mts == mt & where == 'autosomal')]],
                sex=setNames(lapply(sex.chrom.names, function(sc) burdens[[which(mts == mt & where == sc)]]),
                    sex.chrom.names))
        }), muttypes)

        calls <- cbind(setnames(data.table(x=target.fdr), old='x', new='target.fdr'),
            data.table(gatk.idx=sort(cand[seq_len(n.som)])))
        list(metrics=vary_get_metrics(x, 'target.fdr', target.fdr), calls=calls)
    }

    if (progress) {
        p <- progressr::progressor(along=seq_along(target.fdrs))
        progressr::with_progress(changing.fdrs <- lapply(target.fdrs, function(t) { r <- one_fdr(t); p(amount=1); r }), enable=TRUE)
    } else {
        changing.fdrs <- lapply(target.fdrs, one_fdr)
    }

    list(metrics=rbindlist(lapply(changing.fdrs, `[[`, 'metrics')),
         calls=rbindlist(lapply(changing.fdrs, `[[`, 'calls')))
}


# The implementation that vary_target_fdr() replaces (call_mutations() and
# compute_mutburden() rerun per target FDR in future workers), kept for the
# tests that compare the two.
vary_target_fdr_r <- function(object, target.fdrs, selected.target.fdr=object@call.mutations$target.fdr, make.copy=TRUE, progress=TRUE) {
    target.fdrs <- unique(sort(c(selected.target.fdr, target.fdrs)))

    # do not alter the original gatk data.table. all SCAN2 methods update
    # the data.table by reference.
    x <- object
    if (make.copy)
        x <- data.table::copy(object)  

    # Just encapsulates the work so we can optionally call with_progress
    do_work <- function(p) {
        # No limit on the size of globals: with a finite limit, future
        # measures every global (objectSize() walks the whole SCAN2 object)
        # before each run. The limit was 10 GB; a whole-genome object is 2-2.5 GB.
        withr::local_options(future.globals.maxSize=+Inf)
        ret <- future.apply::future_lapply(target.fdrs, function(target.fdr) {
                x <- call_mutations(x, target.fdr=target.fdr)
                x <- compute_mutburden(x)

                metrics <- vary_get_metrics(x, 'target.fdr', target.fdr)
                calls <- vary_get_calls(x, 'target.fdr', target.fdr)
                if (progress) p(amount=1)
                list(metrics=metrics, calls=calls)
            },
            future.globals=list(x=x, progress=progress, p=p)
        )
        ret
    }

    if (progress) {
        p <- progressr::progressor(along=seq_along(target.fdrs))
        progressr::with_progress(changing.fdrs <- do_work(p), enable=TRUE)
    } else {
        changing.fdrs <- do_work(NULL)
    }

    list(metrics=rbindlist(lapply(changing.fdrs, `[[`, 'metrics')),
         calls=rbindlist(lapply(changing.fdrs, `[[`, 'calls')))
}
