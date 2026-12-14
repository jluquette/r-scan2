#' @describeIn show_gatk Print a whole [SCAN2][SCAN2-class] object: a header
#'   (versions, genome, cell and bulk IDs, sex, region) followed by each
#'   `show_*()` section in pipeline order. Called when an object is
#'   auto-printed.
setMethod("show", "SCAN2", function(object) {
    cat("#", is(object)[[1]], "\n")
    cat("# r-scan2 package version:", object@package.version, "\n")
    cat(paste0("# SCAN2 pipeline version: ", object@pipeline.version['version'],
        ", buildnum: ", object@pipeline.version['buildnum'],
        ", githash: ", object@pipeline.version['githash'], '\n'))
    if (!is.null(object@region)) {
        cat("#   Region:")
        if (length(object@region) > 1) {
            cat("\n")
            print(object@region)
        } else {
            cat('',length(object@region),'intervals\n')
        }
    }
    cat("#   Genome:", object@genome.string, "\n")
    cat("#   Amplification protocol:", object@amplification, "\n")
    cat("#   Single cell ID:", object@single.cell, "\n")
    cat("#   Bulk ID:", object@bulk, "\n")
    cat("#   Sex assigned at birth:", object@sex, "\n")

    show_gatk(object)
    show_abmodel(object)
    show_mut_models(object)
    show_cigar_data(object)
    show_static_filters(object)
    show_fdr_prior(object)
    show_depth_profile(object)
    show_call_mutations(object)
    show_mutburden(object)
    show_mutsig_rescue(object)
    show_spatial_sensitivity(object)
})

#' Print one section of a SCAN2 object
#'
#' Each `show_*()` function prints one section of the text that is shown when
#' a [SCAN2][SCAN2-class] object is printed: the status of one pipeline step
#' and its key numbers. Call one to look at just that part. Each section
#' prints "(no data)", "(not computed)" or similar when its step has not been
#' run.
#'
#' Sections, in the order printed by `show()`:
#' * `show_gatk()`: number of raw sites in the GATK table.
#' * `show_abmodel()`: the three allele balance model sections below.
#' * `show_abmodel_training_sites()`: number of training hSNPs by phase, the
#'   observed VAF correlation between neighboring hSNPs at distances up to
#'   10 bp, 100 bp, 1 kb, 10 kb and 100 kb (autosomes only), and the number of
#'   resampled hSNPs and hIndels.
#' * `show_abmodel_params()`: model parameters `a`, `b`, `c`, `d` averaged
#'   over chromosomes.
#' * `show_abmodel_ab_distn()`: mean and quartiles of the allele balance
#'   estimate and its uncertainty on autosomes, and, at training hSNPs, the
#'   mean estimate and its correlation with VAF.
#' * `show_mut_models()`: whether mutation models are computed.
#' * `show_cigar_data()`: number of single cell and bulk sites with CIGAR
#'   data.
#' * `show_static_filters()`: SNVs and indels retained, removed or `NA` by
#'   static filters.
#' * `show_fdr_prior()`: candidates, germline hets and maximum burden used
#'   for the FDR prior.
#' * `show_depth_profile()`: mean depth of the single cell and bulk, and the
#'   percentage of the genome below the minimum depths for calling.
#' * `show_call_mutations()`: target FDR, number of calls and of resampled
#'   training sites called, and whether indel calls were suppressed.
#' * `show_mutburden()`: burden lines for SNVs and indels on autosomes and
#'   on each sex chromosome, using the middle 50% of the depth distribution.
#'   Each line is printed by `show_one_mutburden()` and marked INVALID when
#'   the burden cannot be used.
#' * `show_mutsig_rescue()`: rescue target FDR, calls rescued among
#'   candidates, relative error and signature weights.
#' * `show_spatial_sensitivity()`: tile settings and germline and predicted
#'   somatic sensitivity for either, the major and the minor allele.
#'
#' The section functions only have methods for `SCAN2` objects. Printing a
#' [summary.SCAN2][summary.SCAN2-class] object uses its own `show()` method.
#'
#' @param object A [SCAN2][SCAN2-class] object.
#' @param mt For `show_one_mutburden()`: mutation type, `"snv"` or
#'   `"indel"`.
#' @param chrtype For `show_one_mutburden()`: label of the chromosome set,
#'   `"autosomal"` or a sex chromosome name; only its first 5 characters are
#'   printed.
#' @param mb For `show_one_mutburden()`: one row of a burden table from
#'   [compute_mutburden()] (the middle 50% row), with columns `ncalls`,
#'   `callable.sens`, `callable.bp`, `rate.per.gb`, `reason` and
#'   `unsupported.filters`.
#' @return `NULL`, invisibly. Called for the printed output.
#' @family printing
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' show_gatk(x)
#' show_abmodel(x)
#' show_depth_profile(x)
#' show_call_mutations(x)
#' show_mutburden(x)
#' show_one_mutburden(x, mt="snv", chrtype="autosomal",
#'     mb=x@mutburden$snv$autosomal[2, ])
setGeneric("show_gatk", function(object) standardGeneric("show_gatk"))
#' @rdname show_gatk
setMethod("show_gatk", "SCAN2", function(object) {
    cat("#   GATK:")
    if (is.null(object@gatk)) {
        cat(" (no data)\n")
    } else {
        cat('', nrow(object@gatk), "raw sites\n")
    }
})


#' @rdname show_gatk
#' @export
setGeneric("show_abmodel_training_sites", function(object) standardGeneric("show_abmodel_training_sites"))
#' @rdname show_gatk
setMethod("show_abmodel_training_sites", "SCAN2", function(object) {
    cat("#   AB model training hSNPs:")
    if (!('training.site' %in% colnames(object@gatk))) {
        cat(" (no data)\n")
    } else if (nrow(object@gatk[training.site==TRUE]) == 0) {
        cat(" (training data removed, likely minimized SCAN2 object)\n")
    } else {
        # germline indels are not used for AB model training
        per.hap <- object@gatk[training.site==TRUE & muttype == 'snv', .N, by=phased.gt]
        cat('', sum(per.hap$N),
            paste('phasing:', toString(per.hap[, paste0(phased.gt, '=', N)])), '\n')

        neighbor.approx <- approx_abmodel_covariance(object, bin.breaks=10^(0:5))
        # Get average AB model covariance over chroms; do not consider sex chroms
        neighbor.approx <- neighbor.approx[!(chr %in% get_sex_chroms(object)), .(observed.cor=mean(observed.cor, na.rm=TRUE)), by=bin]
        cors <- round(neighbor.approx$observed.cor, 3)
            cat('#       OBSERVED VAF correlation between neighboring hSNPs:\n')
        cat('#           <10 bp', cors[1], '| <100 bp', cors[2],
            '| <1000 bp', cors[3], '| <10 kbp', cors[4], '| <100 kbp', cors[5], '\n')
        if ('resampled.training.site' %in% colnames(object@gatk)) {
            cat('#        ', nrow(object@gatk[resampled.training.site == TRUE & muttype == 'snv']),
                'resampled hSNPs\n')
            cat('#        ', nrow(object@gatk[resampled.training.site == TRUE & muttype == 'indel']),
                'resampled hIndels\n')
        }
    }
})
    

#' @rdname show_gatk
#' @export
setGeneric("show_abmodel_params", function(object) standardGeneric("show_abmodel_params"))
#' @rdname show_gatk
setMethod("show_abmodel_params", "SCAN2", function(object) {
    cat("#   AB model parameters:")
    if (is.null(ab_fits(object))) {
        cat(" (no data)\n")
    } else {
        cat(sprintf('\n#       average (over chromosomes): a=%0.3f, b=%0.3f, c=%0.3f, d=%0.3f\n',
            mean(ab_fits(object)$a),
            mean(ab_fits(object)$b),
            mean(ab_fits(object)$c),
            mean(ab_fits(object)$d)))
    }
})


#' @rdname show_gatk
#' @export
setGeneric("show_abmodel_ab_distn", function(object) standardGeneric("show_abmodel_ab_distn"))
#' @rdname show_gatk
setMethod("show_abmodel_ab_distn", "SCAN2", function(object) {
    cat("#   Allele balance:")
    if (is.null(object@ab.estimates)) {
        cat(" (not computed)\n")
    } else {
        sex.chroms <- get_sex_chroms(object)
        cat('\n#       mean (0 is neutral):',
            object@gatk[!(chr %in% sex.chroms), round(mean(gp.mu), 3)], '\n')

        s <- object@gatk[!(chr %in% sex.chroms), summary(gp.sd)]
        cat('#       uncertainty (Q25, median, Q75):',
            round(s['1st Qu.'], 3),
            round(s['Median'], 3),
            round(s['3rd Qu.'], 3), '\n')
        if ('training.site' %in% colnames(object@gatk) && nrow(object@gatk[training.site==TRUE]) > 0) {
            xs <- object@gatk[!(chr %in% sex.chroms) & training.site==TRUE & muttype == 'snv',
                .(mean=round(mean(gp.mu),3), cor=round(cor(af, match_ab(af, ab), use='complete.obs'), 3))]
            cat('#       mean at training hSNPs:', xs$mean, '\n')
            cat('#       (ab, VAF) correlation at training hSNPs:', xs$cor, '\n')
        }
    }
})


#' @rdname show_gatk
#' @export
setGeneric("show_abmodel", function(object) standardGeneric("show_abmodel"))
#' @rdname show_gatk
setMethod("show_abmodel", "SCAN2", function(object) {
    show_abmodel_training_sites(object)
    show_abmodel_params(object)
    show_abmodel_ab_distn(object)
})

    
#' @rdname show_gatk
#' @export
setGeneric("show_mut_models", function(object) standardGeneric("show_mut_models"))
#' @rdname show_gatk
setMethod("show_mut_models", "SCAN2", function(object) {
    cat("#   Mutation models:")
    if (is.null(object@mut.models)) {
        cat(" (not computed)\n")
    } else {
        cat(" computed\n")
    }
})


#' @rdname show_gatk
#' @export
setGeneric("show_cigar_data", function(object) standardGeneric("show_cigar_data"))
#' @rdname show_gatk
setMethod("show_cigar_data", "SCAN2", function(object) {
    cat("#   CIGAR data:")
    if (is.null(object@cigar.data)) {
        cat(" (no data)\n")
    } else {
        cat(' single cell:', object@cigar.data$sc.sites, "sites, ")
        cat('bulk:', object@cigar.data$bulk.sites, "sites\n")
    }
})


#' @rdname show_gatk
#' @export
setGeneric("show_static_filters", function(object) standardGeneric("show_static_filters"))
#' @rdname show_gatk
setMethod("show_static_filters", "SCAN2", function(object) {
    cat("#   Static filters: ")
    if (!('static.filter' %in% colnames(object@gatk))) {
        cat("(not applied)\n")
    } else {
        if ('mode' %in% names(object@static.filter.params))  # supporting older versions of SCAN2 objects
            cat(paste0('mode=', object@static.filter.params$mode))
        cat('\n')
        na_or_val <- function(x, val=0) ifelse(is.na(x), val, x)
        for (mt in c('snv', 'indel')) {
            tb <- table(object@gatk[muttype == mt, static.filter], useNA='always')
            cat(sprintf('#       %6s: %8d retained %8d removed %8d NA\n',
                mt, na_or_val(tb['TRUE']), na_or_val(tb['FALSE']), na_or_val(tb['NA'])))
        }
    }
})


#' @rdname show_gatk
#' @export
setGeneric("show_fdr_prior", function(object) standardGeneric("show_fdr_prior"))
#' @rdname show_gatk
setMethod("show_fdr_prior", "SCAN2", function(object) {
    cat("#   FDR prior data: ")
    if (is.null(object@fdr.prior.data)) {
        cat("(not computed)\n")
    } else {
        if ('mode' %in% names(object@fdr.prior.data))  # supporting older versions of SCAN2 objects
            cat(paste0('mode=', object@fdr.prior.data$mode))
        cat('\n')
        #for (mt in names(object@fdr.prior.data)) {
        for (mt in c('snv', 'indel')) {
            cat(sprintf("#       %6s: %8d candidates %8d germline hets %8d max burden\n",
                mt, object@fdr.prior.data[[mt]]$candidates.used,
                object@fdr.prior.data[[mt]]$hsnps.used,
                object@fdr.prior.data[[mt]]$burden[2]))
        }
    }
})


#' @rdname show_gatk
#' @export
setGeneric("show_depth_profile", function(object) standardGeneric("show_depth_profile"))
#' @rdname show_gatk
setMethod("show_depth_profile", "SCAN2", function(object) {
    cat("#   Depth profile: ")
    if (is.null(object@depth.profile)) {
        cat("(not added)\n")
    } else {
        mc=mean_coverage(object)
        cat(sprintf('\n#   mean depth: single cell: %0.2fx,   bulk: %0.2fx (max DP set to %d)\n',
            # as.integer(clamp.dp) - temporarily necessary to address bug in the SCAN2 snakemake
            # pipeline that saved clamp.dp as a string.
            mc['single.cell'], mc['bulk'], as.integer(object@depth.profile$clamp.dp)))
        for (mt in c('snv', 'indel')) {
            sfp <- object@static.filter.params[[mt]]
            dptab <- object@depth.profile$dptab
            cat(sprintf("#       %6s: genome <:   min. bulk DP %0.1f%%,   min. sc DP %0.1f%%,   either %0.1f%%\n",
                mt,
                100*sum(dptab[, 1:sfp$min.bulk.dp])/sum(dptab),
                100*sum(dptab[1:sfp$min.sc.dp,])/sum(dptab),
                100*(1 - (sum(dptab[(sfp$min.sc.dp+1):nrow(dptab),(sfp$min.bulk.dp+1):ncol(dptab)])/sum(dptab)))))
        }
    }
})


#' @rdname show_gatk
#' @export
setGeneric("show_call_mutations", function(object) standardGeneric("show_call_mutations"))
#' @rdname show_gatk
setMethod("show_call_mutations", "SCAN2", function(object) {
    cat("#   Somatic mutation calls: ")
    if (is.null(object@call.mutations)) {
        cat("(not called)\n")
    } else {
        cat(sprintf("target.fdr=%0.3f\n",
            object@call.mutations$target.fdr))
        for (mt in c('snv', 'indel')) {
            cat(sprintf("#       %6s: %8d called %8d resampled training calls\n",
                mt,
                as.integer(object@call.mutations[[paste0(mt, '.pass')]]),
                as.integer(object@call.mutations[[paste0(mt, '.resampled.training.pass')]])))
        }
        if (object@call.mutations$suppress.all.indels) {
            cat("#       ALL indel calls have been suppressed (insufficient number of single cells in cross-sample filter\n")
        } else if (object@call.mutations$suppress.shared.indels) {
            cat("#       indel calls shared between cells have been suppressed (insufficient number of unique individuals in cross-sample filter\n")
        }
    }
})


#' @rdname show_gatk
#' @export
show_one_mutburden <- function(object, mt, chrtype, mb) {
    cat(sprintf("#       %6s %5s: %6d calls,   %0.1f%% sens,   %0.3f callable Gbp,   %0.1f muts/haploid Gbp,   %0.1f muts per genome%s%s%s\n",
        mt, substr(chrtype, 1, 5),
        mb$ncalls, 100*mb$callable.sens, mb$callable.bp/1e9, mb$rate.per.gb, mutburden(object, muttype=mt),
        # all "reason" entries are identical
        ifelse(any(mb$reason != ''), paste0(' (INVALID: ', mb$reason[1], ')'), ''),
        ifelse(any(mb$unsupported.filters), ' (INVALID: static.filter.params)', ''),
        ifelse(mt=='indel' & (object@call.mutations$suppress.all.indels | object@call.mutations$suppress.shared.indels), ' (INVALID: cross-sample panel insufficient)', '')
    ))
}

#' @rdname show_gatk
#' @export
setGeneric("show_mutburden", function(object) standardGeneric("show_mutburden"))
#' @rdname show_gatk
setMethod("show_mutburden", "SCAN2", function(object) {
    cat("#   Somatic mutation burden: ")
    if (is.null(object@mutburden)) {
        cat("(not computed)\n")
    } else {
        cat('trimmed mean using mutations in middle 50% of depth distn\n')
        for (mt in c('snv', 'indel')) {
            mb <- object@mutburden[[mt]]   #[2,]  # row 2 is middle 50%
            for (chrtype in c('autosomal', 'sex')) {
                if (chrtype == 'sex') {
                    for (chrom in names(mb[[chrtype]])) {
                        show_one_mutburden(object=object, mt=mt, chrtype=chrom, mb[[chrtype]][[chrom]][2,])
                    }
                } else {
                    show_one_mutburden(object=object, mt=mt, chrtype=chrtype, mb[[chrtype]][2,])
                }
            }
        }
    }
})


#' @rdname show_gatk
#' @export
setGeneric("show_mutsig_rescue", function(object) standardGeneric("show_mutsig_rescue"))
#' @rdname show_gatk
setMethod("show_mutsig_rescue", "SCAN2", function(object) {
    cat("#   Mutation rescue by signature: ")
    if (is.null(object@mutsig.rescue)) {
        cat("(not computed)\n")
    } else {
        # XXX: assumes SNV and indel use the same FDR.  currently correct, may break later
        cat(sprintf('rescue.target.fdr=%0.3f\n',
            object@mutsig.rescue[['snv']]$rescue.target.fdr))
        for (mt in c('snv', 'indel')) {
            msr <- object@mutsig.rescue[[mt]]
            cat(sprintf("#       %6s: %6d/%d candidates rescued,   %0.1f%% rel. error,   sig. weights:  %0.3f true,   %0.3f artifact\n",
                mt, nrow(object@gatk[muttype == mt & rescue]), msr$nmuts,
                100*msr$relative.error, msr$weight.true, msr$weight.artifact))
        }
    }
})



#' @rdname show_gatk
#' @export
setGeneric("show_spatial_sensitivity", function(object) standardGeneric("show_spatial_sensitivity"))
#' @rdname show_gatk
setMethod("show_spatial_sensitivity", "SCAN2", function(object) {
    cat("#   Spatial sensitivity: ")
    ss <- object@spatial.sensitivity
    if (is.null(ss)) {
        cat("(not computed)\n")
    } else {
        cat(sprintf("applies only to VAF-based calling (NOT mutsig rescue!)\n#       tiles of width %d, neighborhood size for training hSNPs %d (%d tiles)\n",
            ss$tilewidth, ss$tilewidth * (1 + 2*ss$neighborhood.tiles),
            ss$neighborhood.tiles))
        ss <- object@spatial.sensitivity$somatic.sensitivity
        cat("#                  either allele              maj allele               min allele\n")
        cat("#              germ.   predicted (SD)   germ.   predicted (SD)   germ.   predicted (SD)\n")
        for (mt in c('snv', 'indel')) {
            cat(sprintf("#       %6s: %2.1f%%   %2.1f%% +/- %2.1f   %2.1f%%   %2.1f%% +/- %2.1f   %2.1f%%   %2.1f%% +/- %2.1f\n",
                mt,
                100*ss[[mt]]['germline.training', 'both'],
                100*ss[[mt]]['predicted.somatic.mean', 'both'],
                100*ss[[mt]]['predicted.somatic.stdev', 'both'],
                100*ss[[mt]]['germline.training', 'maj'],
                100*ss[[mt]]['predicted.somatic.mean', 'maj'],
                100*ss[[mt]]['predicted.somatic.stdev', 'maj'],
                100*ss[[mt]]['germline.training', 'min'],
                100*ss[[mt]]['predicted.somatic.mean', 'min'],
                100*ss[[mt]]['predicted.somatic.stdev', 'min']))
        }

        # Don't show these yet. They're experimental and will likely only confuse users.
        #b <- object@spatial.sensitivity$burden
        #cat(sprintf("#      EXPERIMENTAL! equal-allele burden genome-wide estimates:\n"))
        #for (mt in c('snv', 'indel')) {
            #cat(sprintf("#       %6s: %0.1f (95%% CI: %0.1f-%0.1f)\n",
                #mt, b[[mt]]$median, b[[mt]]$ci95[1], b[[mt]]$ci95[2]))
        #}
    }
})
