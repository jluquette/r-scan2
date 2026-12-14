setClassUnion('null.or.df', c('NULL', 'data.frame'))
setClassUnion('null.or.dt.or.raw', c('NULL', 'data.table', 'raw'))
setClassUnion('null.or.Seqinfo', c('NULL', 'Seqinfo'))
setClassUnion('null.or.GRanges', c('NULL', 'GRanges'))
setClassUnion('null.or.list', c('NULL', 'list'))
setClassUnion('null.or.logical', c('NULL', 'logical'))
setClassUnion('null.or.character', c('NULL', 'character'))

# if adding new slots to the class, be sure to update concat(...)
# to combine the slots properly.

#' The SCAN2 analysis object
#'
#' A `SCAN2` object holds the full analysis of one single cell against its
#' matched bulk: the configuration, the table of every candidate and germline
#' site with its read counts and per-site test results, and the results of
#' each pipeline step. It is created empty by [make_scan()] and filled in by
#' the pipeline steps in this family, usually all at once by
#' [run_pipeline()].
#'
#' Each pipeline step fills one or more slots and usually adds columns to
#' the `@gatk` table. Slots of steps that have not been run are `NULL`; a
#' step that needs an earlier one stops with a message naming it. A
#' whole-genome object is large: `@gatk` has a row for every candidate and
#' germline site. Use
#' [summary()][make_summary_scan2] to make a much smaller
#' [summary.SCAN2][summary.SCAN2-class] object for sharing and plotting.
#'
#' The `@gatk` table is a [data.table::data.table] and pipeline steps add
#' columns to it by reference. An object returned from a step therefore
#' shares that table with its input: use [data.table::copy()] on the object
#' first to keep the input unchanged.
#'
#' Objects processed in parallel cover one chunk of the genome each (their
#' `@region`) and are joined with [concat()].
#'
#' @slot package.version Version of scan2 that made the object, from
#'   [get_rscan2_version()].
#' @slot pipeline.version Named character vector (`version`, `buildnum`,
#'   `githash`) describing the SCAN2 Snakemake pipeline that prepared the
#'   input files; `NA` when not given.
#' @slot config The parsed configuration (a list, see [read_config()]).
#' @slot region [GenomicRanges::GRanges] of the chunk this object covers, or
#'   `NULL` for no restriction.
#' @slot analysis.regions [GenomicRanges::GRanges] of all regions analysed,
#'   from the configuration's `analysis_regions`.
#' @slot genome.string Genome name: `"hs37d5"`, `"hg38"` or `"mm10"`.
#' @slot genome.seqinfo The genome's [GenomeInfoDb::Seqinfo].
#' @slot single.cell Sample name of the single cell.
#' @slot bulk Sample name of the matched bulk.
#' @slot sex `"male"` or `"female"`, lower case.
#' @slot amplification Whole-genome amplification method of the single cell
#'   in upper case (e.g. `"PTA"`, `"MDA"`), or `"UNKNOWN"`.
#' @slot gatk The site table: one row per variant site with read counts,
#'   annotations and the columns added by each pipeline step. A
#'   [data.table::data.table].
#' @slot integrated.table.path Path of the integrated table the `@gatk`
#'   table was read from.
#' @slot ab.fits Data frame of allele balance model parameters (`a`, `b`,
#'   `c`, `d`, `logp`), one row per chromosome. See [add_ab_fits()].
#' @slot static.filter.params Static filter parameters: lists `snv` and
#'   `indel` from [parse_static_filter_params()], plus `mode` once
#'   [compute_static_filters()] has run.
#' @slot ab.estimates Data frame recording the number of sites with allele
#'   balance estimates. See [compute_ab_estimates()].
#' @slot mut.models Data frame recording the number of sites with mutation
#'   model p-values. See [compute_models()].
#' @slot cigar.data Data frame recording the number of single cell and bulk
#'   sites with CIGAR counts. See [add_cigar_data()].
#' @slot excess.cigar.scores List (`snv`, `indel`) of the CIGAR score
#'   cutoffs. See [compute_excess_cigar_scores()].
#' @slot fdr.prior.data List (`snv`, `indel`, `mode`) of the data used to
#'   estimate FDR priors. See [compute_fdr_prior_data()].
#' @slot fdr List (`snv`, `indel`, `mode`) recording the number of sites
#'   given an FDR. See [compute_fdr()].
#' @slot call.mutations List of call counts and settings. See
#'   [call_mutations()].
#' @slot depth.profile List (`dptab`, `dptabs.sex`, `clamp.dp`) of joint
#'   single cell and bulk depth tables. See [add_depth_profile()].
#' @slot binned.counts List (`sc`, `bulk`) of binned read count tables. See
#'   [add_binned_counts()].
#' @slot mutburden List (`snv`, `indel`) of mutation burden estimates. See
#'   [compute_mutburden()].
#' @slot mutsig.rescue Results of mutation signature-based rescue, or `NULL`.
#' @slot spatial.sensitivity List of the tiled sensitivity covariates,
#'   models and burden estimates. See [add_sensitivity_covariates()] and
#'   [compute_sensitivity_models()].
#' @family scan2 objects: building and pipeline steps
#' @template ai-note
#' @rdname SCAN2-class
#' @export
#' @examples
#' x <- example_scan2()
#' x
#' x@single.cell
#' head(x@gatk[, .(chr, pos, refnt, altnt, muttype, scalt, dp, pass)])
setClass("SCAN2", slots=c(
    package.version='null.or.character',
    pipeline.version='null.or.character',
    config='null.or.list',
    region='null.or.GRanges',
    analysis.regions='null.or.GRanges',
    genome.string='character',
    genome.seqinfo='null.or.Seqinfo',
    single.cell='character',
    bulk='character',
    sex='character',
    amplification='character',
    gatk="null.or.dt.or.raw",
    integrated.table.path='null.or.character',
    ab.fits='null.or.df',
    static.filter.params='null.or.list',
    ab.estimates='null.or.df',
    mut.models='null.or.df',
    cigar.data='null.or.df',
    excess.cigar.scores='null.or.list',
    fdr.prior.data='null.or.list',
    fdr='null.or.list',
    call.mutations='null.or.list',
    depth.profile='null.or.list',
    binned.counts='null.or.list',
    mutburden='null.or.list',
    mutsig.rescue='null.or.list',
    spatial.sensitivity='null.or.list'))


# Just a wrapper on read_yaml for now.  Maybe some other handy parsing (or
# checking) later.

#' Read a SCAN2 configuration file
#'
#' Reads the YAML configuration file written by the SCAN2 Snakemake
#' pipeline (`scan.yaml`) into a list. [make_scan()] calls it when given
#' `config.path`.
#'
#' The file is parsed with [yaml::read_yaml()] and nothing is checked or
#' changed. Settings use the pipeline's underscore names, e.g. `genome`,
#' `bulk_sample`, `analysis_regions`, `snv_min_sc_dp` and `target_fdr`.
#'
#' @param file.name Path to the YAML configuration file.
#' @return A named list with one element per setting.
#' @family scan2 objects: building and pipeline steps
#' @template ai-note
#' @export
#' @examples
#' cfg <- read_config(system.file("extdata", "legacy_tiny_config.yaml", package="scan2"))
#' cfg$genome
#' cfg$analysis_regions
read_config <- function(file.name) {
    yaml::read_yaml(file.name)
}

# "flip" the GP mu around 0 to best match the AF of each candidate mutation. 
match_ab <- function(af, gp.mu) {
    ifelse(af < 1/2, -abs(gp.mu), abs(gp.mu))
}

# currently will always fire when SCAN2 is built from chunked objects.
# firing isn't a problem, just causes a warning message.
# need to define what the "full genome" is (in terms of GRanges objects)
# for the recognized genomes.
check_chunked <- function(object, message) {
    if (is.null(object@analysis.regions))
        warning('slot @analysis.regions not found.  This SCAN2 object was probably generated by an older (incompatible) SCAN2 package.')
    if (is.null(object@region))
        warning('slot @region is NULL.  Probably safe to ignore this message.')

    not.covered <- GenomicRanges::countOverlaps(object@analysis.regions, object@region, type='within') == 0
    if (any(not.covered))
        warning(paste('this object may be a chunked (for parallelization) object.  found', sum(not.covered), 'analysis regions not covered:', message))
}

#' Version of the installed scan2 package
#'
#' Returns a version string for the installed scan2 package. [make_scan()]
#' records it in the object's `@package.version` slot, so that results can
#' be traced to the code that made them.
#'
#' @return A character string with attribute `source`. If scan2 was
#'   installed from GitHub (e.g. by `devtools::install_github()`), the
#'   commit SHA with `source="github_commit"`; otherwise the package version
#'   and `Date` field joined by `-` with `source="package_metadata"`. The date
#'   part is empty when DESCRIPTION has no `Date` field.
#' @family scan2 objects: building and pipeline steps
#' @template ai-note
#' @export
#' @examples
#' get_rscan2_version()
get_rscan2_version <- function() {
    v <- utils::packageDescription('scan2')

    # If r-scan2 was installed by devtools:install_github(), the GithubSHA1
    # will be recorded in the package information. If so, return the commit
    # short tag.
    if ('GithubSHA1' %in% names(v)) {
        commit.id <- v$GithubSHA1
        attr(commit.id, 'source') <- 'github_commit'
        return(commit.id)
    } else {
        version.string <- paste(v$Version, v$Date, sep='-')
        attr(version.string, 'source') <- 'package_metadata'
        return(version.string)
    }
}


# The user must supply a SCAN2 configuration as either:
#       1. a path to the .yaml file or
#       2. the parsed list stored in another SCAN2 object's @config slot
# Only one of the above two methods can be used.
# "Pipeline" versioning refers to the external snakemake pipeline that
# prepares input for the R SCAN2 library to analyze.

#' Create an empty SCAN2 object
#'
#' Creates a [SCAN2][SCAN2-class] object for one single cell from a SCAN2
#' configuration. The object holds the configuration, sample names, genome
#' and filter parameters, but no data: the pipeline steps (see
#' [run_pipeline()]) add the data.
#'
#' Give exactly one of `config` and `config.path`. The genome must be one
#' of those supported by [genome_string_to_seqinfo_object()]. The
#' amplification method is looked up for `single.cell` in the
#' configuration's `amplification` list; it is `"UNKNOWN"` if absent. Static
#' filter parameters and analysis regions are parsed from the configuration
#' by [parse_static_filter_params()] and
#' [parse_analysis_regions_to_granges()].
#'
#' The SCAN2 pipeline makes one object per parallel chunk, with `region`
#' set to the chunk, and joins them with [concat()].
#'
#' @param config A parsed configuration list, e.g. from [read_config()] or
#'   the `@config` slot of another SCAN2 object.
#' @param config.path Path to the YAML configuration file.
#' @param single.cell Sample name of the single cell to analyse. The default
#'   placeholder is only useful for objects that are not tied to one cell,
#'   e.g. when building the integrated table.
#' @param region A [GenomicRanges::GRanges] restricting the object to part
#'   of the genome (a chunk for parallel processing), or `NULL` for no
#'   restriction.
#' @param pipeline.version,pipeline.buildnum,pipeline.githash Version,
#'   build number and git hash of the SCAN2 Snakemake pipeline that prepared
#'   the input, stored in `@pipeline.version`.
#' @return A [SCAN2][SCAN2-class] object with all data slots `NULL`. An error
#'   if both `config` and `config.path` are given or the genome is not
#'   supported.
#' @family scan2 objects: building and pipeline steps
#' @template ai-note
#' @export
#' @examples
#' x <- make_scan(config.path=system.file("extdata", "legacy_tiny_config.yaml", package="scan2"),
#'     single.cell="h25")
#' c(x@single.cell, x@bulk, x@genome.string, x@sex, x@amplification)
#' is.null(x@gatk)   # no data yet
#'
#' # A chunk covering 1 Mb, made from the configuration of an existing object
#' chunk <- make_scan(config=x@config, single.cell="h25",
#'     region=GenomicRanges::GRanges("22:30000000-30999999"))
#' chunk@region
make_scan <- function(config, config.path, single.cell='NOT_SPECIFIED_BY_USER', region=NULL,
    pipeline.version=NA, pipeline.buildnum=NA, pipeline.githash=NA)
{
    if (!missing(config) && !missing(config.path))
        stop('only one of `config` or `config.path` can be specified, but was called with both')

    # otherwise, config is already what we want
    if (!missing(config.path))
        config <- read_config(config.path)

    # Single cells may be missing from the amplification list, or the
    # amplification list may be absent from the config altogether.
    amplification <- config$amplification[[single.cell]]
    amplification <- if (is.null(amplification)) 'UNKNOWN' else toupper(amplification)

    object <- new("SCAN2",
        package.version=get_rscan2_version(),
        pipeline.version=c(
            # Need as.character in case no version info supplied: (NA,NA,NA) is type=logical
            version=as.character(pipeline.version),
            buildnum=as.character(pipeline.buildnum),
            githash=as.character(pipeline.githash)),
        config=config,
        sex=tolower(config$sex),
        amplification=amplification,
        single.cell=single.cell,
        bulk=config$bulk_sample,
        genome.string=config$genome,
        # calling genome.string.to.* will ensure genome.string is valid
        genome.seqinfo=genome_string_to_seqinfo_object(config$genome),
        region=region,
        static.filter.params=parse_static_filter_params(config),
        analysis.regions=parse_analysis_regions_to_granges(config),
        depth.profile=NULL,
        binned.counts=NULL,
        gatk=NULL,
        ab.fits=NULL,
        ab.estimates=NULL,
        mut.models=NULL,
        cigar.data=NULL,
        excess.cigar.scores=NULL,
        fdr.prior.data=NULL,
        fdr=NULL,
        call.mutations=NULL,
        mutburden=NULL,
        mutsig.rescue=NULL,
        spatial.sensitivity=NULL)
    object
}


# Extract all static filter params from the configuration file

#' Parse filter parameters and analysis regions from a configuration
#'
#' Helpers of [make_scan()]. `parse_static_filter_params()` collects the
#' static filter parameters for SNVs and indels; `parse_analysis_regions_to_granges()`
#' turns the configuration's analysis regions into ranges.
#'
#' `parse_static_filter_params()` reads the settings
#' `<muttype>_min_sc_alt`, `_min_sc_dp`, `_max_bulk_alt`, `_max_bulk_af`,
#' `_max_bulk_binom_prob`, `_min_bulk_dp`, `_exclude_dbsnp`,
#' `_cigar_id_score_quantile_cutoff` and `_cigar_hs_score_quantile_cutoff`
#' (as `cg.id.q` and `cg.hs.q`). It adds four cross-sample panel parameters
#' that cannot be set in the configuration: `panel.use` (`FALSE` for SNVs,
#' `TRUE` for indels), `panel.allow.missing=TRUE` (a site absent from the
#' panel passes), `panel.max.unique.donors=1` and `panel.max.out=2`. Change
#' them with [update_static_filter_params()].
#'
#' `parse_analysis_regions_to_granges()` parses `analysis_regions`, a
#' vector of GATK-style intervals `chrom:start-end` (1-based, both ends
#' inclusive), and merges overlapping and adjacent ones with
#' [GenomicRanges::reduce()].
#'
#' @param config A parsed configuration list (see [read_config()]).
#' @return `parse_static_filter_params()`: a list with elements `snv` and
#'   `indel`, each a named list of parameters. A setting missing from the
#'   configuration is `NULL`.
#'
#'   `parse_analysis_regions_to_granges()`: a [GenomicRanges::GRanges] with
#'   the genome's Seqinfo.
#' @family scan2 objects: building and pipeline steps
#' @template ai-note
#' @keywords internal
#' @export
#' @examples
#' cfg <- read_config(system.file("extdata", "legacy_tiny_config.yaml", package="scan2"))
#' str(parse_static_filter_params(cfg)$snv)
#' parse_analysis_regions_to_granges(cfg)
parse_static_filter_params <- function(config) {
    setNames(lapply(c('snv', 'indel'), function(mt) {
        list(
            min.sc.alt=config[[paste0(mt, '_min_sc_alt')]],
            min.sc.dp=config[[paste0(mt, '_min_sc_dp')]],
            max.bulk.alt=config[[paste0(mt, '_max_bulk_alt')]],
            max.bulk.af=config[[paste0(mt, '_max_bulk_af')]],
            max.bulk.binom.prob=config[[paste0(mt, '_max_bulk_binom_prob')]],
            min.bulk.dp=config[[paste0(mt, '_min_bulk_dp')]],
            exclude.dbsnp=config[[paste0(mt, '_exclude_dbsnp')]],
            cg.id.q=config[[paste0(mt, '_cigar_id_score_quantile_cutoff')]],
            cg.hs.q=config[[paste0(mt, '_cigar_hs_score_quantile_cutoff')]],
            # Some cross-sample panel parameters that are currently not configurable
            # via the usual process. For now, use update_static_filter_params() to change.
            panel.use=mt != 'snv',    # apply the panel or not? 
            # IMPORTANT!! allow.missing was historically FALSE.  It is only recommended
            # for very large panels.
            panel.allow.missing=TRUE,                   # if a site is missing, does it PASS?
            panel.max.unique.donors=1,
            panel.max.out=2
        )
    }), c('snv', 'indel'))
}


# Format of GATK intervals: chrom:start-end
# positions are 1-indexed, inclusive on both sides
#' @rdname parse_static_filter_params
#' @export
parse_analysis_regions_to_granges <- function(config) {
    split1 <- strsplit(config$analysis_regions, ':')
    split2 <- strsplit(sapply(split1, `[`, 2), '-')

    # reduce(): the full range data is still stored in config if needed later
    GenomicRanges::reduce(GenomicRanges::GRanges(
        seqnames=sapply(split1, `[`, 1),
        ranges=IRanges::IRanges(start=as.integer(sapply(split2, `[`, 1)),
                                end=as.integer(sapply(split2, `[`, 2))),
        seqinfo=genome_string_to_seqinfo_object(config$genome)))
}


setValidity("SCAN2", function(object) {
    if (length(object@genome.string) != 1)
        return("must provide exactly one genome name")

    if (!is.null(object@genome.seqinfo)) {
        if (!is(object@genome.seqinfo, 'Seqinfo'))
            stop('@genome.seqinfo must be of class Seqinfo')
    }

    if (length(object@single.cell) != 1)
        return("must provide exactly one single cell sample name")

    if (length(object@bulk) != 1)
        return("must provide exactly one bulk sample name")

    if (!is.null(object@region)) {
        if (!is(object@region, 'GRanges')) 
            stop('"region" must be a GRanges object')
        # This isn't possible if we're to combine chunks for the final
        # pipeline steps. Need a check that allows either single region
        # GRanges or the expected full autosome set.
        #
        # Disabling for now, but this isn't safe in general.
        #if (length(object@region) != 1) {
           #stop('"region" must contain exactly 1 range')
        #}
    }

    if (!is.null(object@gatk)) {
        if (ncol(object@gatk) != 13) {
            return("@gatk must have 13 columns")
        }
        if (!all(colnames(object@gatk)[1:7] ==
                c('chr', 'pos', 'refnt', 'altnt', 'dbsnp', 'mq', 'mqrs'))) {
            return("@gatk is improperly formatted")
        }
    }

    if (!is.null(object@ab.fits)) {
        # XXX: should also check that relevant chromosomes are present
        if (!all(colnames(object@ab.fits == c('a', 'b', 'c', 'd', 'logp'))))
            return("@ab.fits is improperly formatted")
    }

    if (!is.null(object@ab.estimates)) {
        if (!all(c('ab', 'gp.mu', 'gp.sd') %in% colnames(object@gatk)))
            return("ab.estimates were not properly imported")
    }

    if (!is.null(object@mut.models)) {
        if (!all(c('abc.pv', 'lysis.pv', 'lysis.beta', 'mda.pv', 'mda.beta')
            %in% colnames(object@gatk)))
            return("mut.models were not properly calculated")
    }

    # XXX: add validator for rest of slots
    return(TRUE)
})


# various steps in the pipeline require certain slots to be filled.
# this function will ensure all slots in 'slots: (character)' are not
# NULL and will generate an error message otherwise.
check_slots <- function(object, slots, abort=TRUE) {
    error.occurred = FALSE
    for (s in slots) {
        if (is.null(slot(object, s))) {
            error.occurred = TRUE
            if (s == 'gatk')
                cat("must import GATK read counts first (see: read.integrated.table())\n")
            if (s == 'ab.fits')
                cat('must import AB model parameters (see: add.ab.fits())\n')
            if (s == 'ab.estimates')
                cat("must import allele balance model estimates first (see: add.ab.estimates())\n")
            if (s == 'cigar.data')
                cat("must import CIGAR data first (see: add.cigar.data())\n")
            if (s == 'excess.cigar.scores')
                cat("must compute excess CIGAR scores first (see: compute.excess.cigar.scores())\n")
            if (s == 'static.filter.params')
                cat("must apply static site filters first (see: add.static.filters())\n")
            if (s == 'fdr.prior.data')
                cat("must compute or import FDR priors first (see: compute.fdr.prior.data())\n")
        }
    }
    if (error.occurred && abort)
        stop("One or more required slots are missing. See above for details.")
    return(error.occurred)
}


# to use: e.g., x <- do.call(concat, xs)
# where xs is a list of SCAN2 chunks. the chunks must not overlap. one day this
# might be enforced programatically

#' Join chunked SCAN2 objects
#'
#' Joins [SCAN2][SCAN2-class] objects that each cover one chunk of the
#' genome for the same single cell into one object. The SCAN2 pipeline
#' processes chunks in parallel and joins them with
#' `do.call(concat, chunks)`.
#'
#' The result is a new object made by [make_scan()] from the first chunk's
#' configuration, with `@region` the union of the chunks' regions and the
#' `@gatk` tables stacked in the order given. The chunks must not overlap;
#' this is not checked.
#'
#' The genome, sample names, static filter parameters, CIGAR data paths,
#' CIGAR score cutoffs, FDR prior data and allele balance fits must be the
#' same in every chunk, or `concat()` stops. These are taken from the first
#' chunk; site counts in `@cigar.data`, `@excess.cigar.scores`, `@fdr`,
#' `@ab.estimates` and `@mut.models` are summed. Slots filled only by
#' whole-genome steps (call results, depth profile, binned counts, burden,
#' sensitivity) and `@integrated.table.path` are not carried over.
#'
#' The result is always a copy, even for one chunk: data.tables returned
#' from forked parallel workers cannot be updated by reference, so the
#' pipeline relies on `concat()` to make fresh ones.
#'
#' @param ... [SCAN2][SCAN2-class] objects, one per chunk.
#' @return A [SCAN2][SCAN2-class] object covering all chunks. An error if
#'   no objects are given or the chunks are inconsistent.
#' @family scan2 objects: building and pipeline steps
#' @template ai-note
#' @export
#' @examples
#' cfg <- system.file("extdata", "legacy_tiny_config.yaml", package="scan2")
#' int.tab <- system.file("extdata", "legacy_tiny_production_integrated_table.tab.gz",
#'     package="scan2")
#' chunks <- lapply(c("22:30000000-30999999", "22:31000000-31999999"), function(r) {
#'     chunk <- make_scan(config.path=cfg, single.cell="h25",
#'         region=GenomicRanges::GRanges(r))
#'     read_integrated_table(chunk, path=int.tab, quiet=TRUE)
#' })
#' sapply(chunks, function(chunk) nrow(chunk@gatk))
#' x <- do.call(concat, chunks)
#' nrow(x@gatk)
#' x@region
setGeneric("concat", function(...) standardGeneric("concat"))
#' @rdname concat
setMethod("concat", signature="SCAN2", function(...) {
    args <- list(...)

    if (length(args) == 0)
        stop('tried to concat() 0 objects')

    # This may seem like a good idea, but it is inconsistent behavior. For args>1
    # the code below creates a concatenated *copy* of the input data, while this
    # would not create a copy.  Copies are unfortunately necessary in counter-
    # intuitive ways. E.g., when returning `data.tables` (which are inside SCAN2
    # objects) from future-parallelized loops (e.g., future_lapply), the memory
    # hackery used by data.table to enable update-by-reference cannot be passed
    # back from forked R child processes. These returned data.tables will then
    # *silently* fail all update-by-ref operations (the `:=` operator), leading
    # to downstream errors when columns that should be present are missing.
    #if (length(args) == 1)
        #return(args[[1]])

    init <- args[[1]]

    ret <- make_scan(config=init@config, single.cell=init@single.cell,
        region=reduce(do.call(c, lapply(args, function(a) a@region))),
        pipeline.version=init@pipeline.version['version'],
        pipeline.buildnum=init@pipeline.version['buildnum'],
        pipeline.githash=init@pipeline.version['githash'])

    # rbindlist quickly concatenates data.tables
    ret@gatk <- rbindlist(lapply(args, function(a) a@gatk))

    ensure_same <- function(l, slot.name, var.name, var.name2) {
        if (missing(var.name) && !missing(var.name2))
            stop("var.name2 only valid if var.name also specified")

        # either all slots are NULL or they have the same value
        if (all(sapply(l, function(element) is.null(slot(element, slot.name))))) {
            return()
        }
        # if var.name isn't supplied, assume that `slot.name` is just a vector
        if (!missing(var.name)) {
            if (missing(var.name2)) {
                if (!all(sapply(l, function(element)
                    all(slot(l[[1]], slot.name)[[var.name]] == slot(element, slot.name)[[var.name]]))))
                    stop(paste('list of SCAN2 chunks cannot be concatenated; slot', slot.name,
                        'does not have consistent values for', var.name))
            } else {
                # very hackish way to allow nested testing
                if (!all(sapply(l, function(element)
                    all(slot(l[[1]], slot.name)[[var.name]][[var.name2]] == slot(element, slot.name)[[var.name]][[var.name2]]))))
                    stop(paste('list of SCAN2 chunks cannot be concatenated; slot', slot.name,
                        'does not have consistent values for', var.name))
            }
        } else {
            if (!all(sapply(l, function(element)
                all(slot(l[[1]], slot.name) == slot(element, slot.name)))))
                stop(paste('list of SCAN2 chunks cannot be concatenated; slot', slot.name,
                    'does not have consistent values'))
        }
    }

    # XXX: TODO: would be nice to ensure same genome object. just not sure how to
    # check equality at the moment.
    ensure_same(args, 'genome.string')
    ensure_same(args, 'single.cell')
    ensure_same(args, 'bulk')

    for (mt in c('snv', 'indel')) {
        ensure_same(args, 'static.filter.params', mt, 'min.sc.alt')
        ensure_same(args, 'static.filter.params', mt, 'min.sc.dp')
        ensure_same(args, 'static.filter.params', mt, 'min.bulk.dp')
        ensure_same(args, 'static.filter.params', mt, 'max.bulk.alt')
        ensure_same(args, 'static.filter.params', mt, 'max.bulk.af')
        ensure_same(args, 'static.filter.params', mt, 'exclude.dbsnp')
        ensure_same(args, 'static.filter.params', mt, 'cg.id.q')
        ensure_same(args, 'static.filter.params', mt, 'cg.hs.q')
        ensure_same(args, 'static.filter.params', mt, 'disable.hs.filter')
    }
    ret@static.filter.params <- init@static.filter.params

    ensure_same(args, 'cigar.data', 'sc.path')
    ensure_same(args, 'cigar.data', 'bulk.path')
    ret@cigar.data <- data.frame(sc.sites=sum(sapply(args, function(a) ifelse(is.null(a@cigar.data), 0, a@cigar.data$sc.sites))),
                               bulk.sites=sum(sapply(args, function(a) ifelse(is.null(a@cigar.data), 0, a@cigar.data$bulk.sites)))
    )

    for (mt in c('snv', 'indel')) {
        ensure_same(args, 'excess.cigar.scores', mt, 'legacy')
        ensure_same(args, 'excess.cigar.scores', mt, 'null.sites')
    }
    ret@excess.cigar.scores <- init@excess.cigar.scores
    ret@excess.cigar.scores$snv$sites <- sum(sapply(args, function(a) ifelse(is.null(a@excess.cigar.scores$snv), 0, a@excess.cigar.scores$snv$sites)))
    ret@excess.cigar.scores$indel$sites <- sum(sapply(args, function(a) ifelse(is.null(a@excess.cigar.scores$indel), 0, a@excess.cigar.scores$indel$sites)))

    # fdr.prior.data: 'fcs' should also be identical, but the list is a little
    # inconvenient to check. the below should detect misuse 99% of the time.
    for (mt in c('snv', 'indel')) {
        ensure_same(args, 'fdr.prior.data', mt, 'bins')
        ensure_same(args, 'fdr.prior.data', mt, 'max.dp')
        ensure_same(args, 'fdr.prior.data', mt, 'candidates.used')
        ensure_same(args, 'fdr.prior.data', mt, 'hsnps.used')
        ensure_same(args, 'fdr.prior.data', mt, 'nt.tab')
        ensure_same(args, 'fdr.prior.data', mt, 'na.tab')
        ensure_same(args, 'fdr.prior.data', mt, 'mode')
    }
    ret@fdr.prior.data <- init@fdr.prior.data

    ret@fdr <- NULL
    if (any(sapply(args, function(a) !is.null(a@fdr)))) {
        ret@fdr <- list()
        for (mt in c('snv', 'indel')) {
            ensure_same(args, 'fdr', mt, 'mode')
            ret@fdr[[mt]] <- data.frame(mode=init@fdr[[mt]]$mode,
                sites=sum(sapply(args, function(a) ifelse(is.null(a@fdr[[mt]]), 0, a@fdr[[mt]]$sites))))
        }
    }

    # policy: ab.fits has to be the same for all chunks being concat()ed
    # if that's true, just use the first one. don't try to as.matrix() a
    # NULL slot.
    if (!all(sapply(args, function(a) is.null(a@ab.fits)))) {
        if (any(sapply(args, function(a) any(as.matrix(init@ab.fits) != as.matrix(a@ab.fits)))))
            stop('@ab.fits must be identical for all concat() elements')
    }
    ret@ab.fits <- init@ab.fits

    ret@ab.estimates <- data.frame(sites=sum(sapply(args, function(a) ifelse(is.null(a@ab.estimates), 0, a@ab.estimates$sites))))

    ret@mut.models <- data.frame(sites=sum(sapply(args, function(a) ifelse(is.null(a@mut.models), 0, a@mut.models$sites))))

    ret
})



#' Read the integrated table into a SCAN2 object
#'
#' First step of the SCAN2 analysis of a single cell: reads the sites of the
#' integrated table (made by [make_integrated_table()]) into the object's
#' `@gatk` table, keeping the read counts of this object's single cell only.
#'
#' Only sites within the object's `@region` are read; all sites if it is
#' `NULL`. Reading and annotation are done by
#' [read_and_annotate_integrated_table()], which adds the single cell's
#' depth (`dp`), alt allele fraction (`af`) and per-haplotype read counts.
#' The path is stored in `@integrated.table.path` because later steps read
#' germline sites from it again (see [compute_ab_estimates()]).
#'
#' @param object A [SCAN2][SCAN2-class] object, usually fresh from
#'   [make_scan()].
#' @param path Path to the bgzipped, tabix-indexed integrated table.
#' @param quiet If `TRUE`, print no progress messages.
#' @return `object` with `@gatk` and `@integrated.table.path` filled. An
#'   error if the table has duplicate sites (same chromosome, position,
#'   reference and alt allele), which indicates a bug.
#' @family scan2 objects: building and pipeline steps
#' @template ai-note
#' @export
#' @examples
#' x <- make_scan(config.path=system.file("extdata", "legacy_tiny_config.yaml", package="scan2"),
#'     single.cell="h25", region=GenomicRanges::GRanges("22:30000000-30999999"))
#' x <- read_integrated_table(x, quiet=TRUE,
#'     path=system.file("extdata", "legacy_tiny_production_integrated_table.tab.gz",
#'         package="scan2"))
#' x@gatk[1:3, .(chr, pos, refnt, altnt, muttype, scref, scalt, dp, af)]
setGeneric("read_integrated_table", function(object, path, quiet=FALSE)
    standardGeneric("read_integrated_table"))
#' @rdname read_integrated_table
setMethod("read_integrated_table", "SCAN2", function(object, path, quiet=FALSE) {
    object@gatk <- read_and_annotate_integrated_table(path=path, sample.id=object@single.cell,
        region=object@region, quiet=quiet)
    object@integrated.table.path <- path

    id <- object@gatk[,paste(chr, pos, refnt, altnt)]
    dupid <- duplicated(id)
    if (sum(dupid)) {
        stop(paste('found', sum(dupid), 'duplicate (chr,pos,refnt,altnt) instances in integrated table. This is likely a bug, please report it.'))
    }

    object
})



# Add AB Gaussian process parameter fits for each chromosome.
# These take a long time to compute, so the snakemake pipeline will almost
# always be necessary here.

#' Add allele balance model fits to a SCAN2 object
#'
#' Loads the fitted parameters of the allele balance (AB) model, one set per
#' chromosome, into the object's `@ab.fits` slot. They are needed by
#' [compute_ab_estimates()].
#'
#' The AB model is a Gaussian process over germline heterozygous SNPs that
#' describes how the balance between the two haplotypes varies along each
#' chromosome in the single cell. Fitting its parameters takes a long time
#' and is done separately, by the SCAN2 Snakemake pipeline or
#' [compute_ab_fits()]. This step only loads the result.
#'
#' @param object A [SCAN2][SCAN2-class] object.
#' @param path Path to an `.rda` file containing a single object: a data
#'   frame with columns `a`, `b`, `c`, `d` and `logp` and one row per
#'   chromosome, named by chromosome.
#' @return `object` with `@ab.fits` filled. The file's contents are not
#'   checked.
#' @family scan2 objects: building and pipeline steps
#' @template ai-note
#' @export
#' @examples
#' x <- make_scan(config.path=system.file("extdata", "legacy_tiny_config.yaml", package="scan2"),
#'     single.cell="h25")
#' x <- add_ab_fits(x, path=system.file("extdata", "legacy_tiny_fits.rda", package="scan2"))
#' x@ab.fits
setGeneric("add_ab_fits", function(object, path)
    standardGeneric("add_ab_fits"))
#' @rdname add_ab_fits
setMethod("add_ab_fits", "SCAN2", function(object, path) {
    object@ab.fits <- get(load(path))
    object
})



# Using tile subsampling, AB model fitting can feasibly be performed on
# a single multicore node.
# AB fits must be computed using all training sites on a chromosome.
# AB fits are produced by sampling 20,000 random parameter 4-tuples. The
# highest logP values are considered the best fits. The random sampling
# is iteratively refined in 'n.steps' steps by restricting random parameter
# sampling to a smaller subset of the space.
#   - samples.per.chunk, n.chunks: compute 'samples.per.chunk' random
#         parameter samplings in 'n.chunks' independent (possibly parallel)
#         threads. samples.per.chunk*n.chunks should be kept at 20,000.
#   - refine.n.steps: number of iterations in which the (a,b,c,d) parameter space
#         is refined and sampled.
#   - refine.top.n: use the top 'top.n' parameter values (by logP) to create the
#         next refined parameter space
#   - n.tiles and hsnp.tilesize: the log-likelihood of (a,b,c,d|training hSNPs)
#         is approximated by breaking the hSNPs into non-overlapping tiles of
#         size hsnp.tilesize. This is necessary because the approximation requires
#         inverting the (#hSNPs x #hSNPs) covariance matrix. Furthermore, the
#         additional information about (a,b,c,d) provided by each tile of hSNPs
#         becomes less and less as more tiles are added. We have found that ~200
#         tiles (=20,000 hSNPs) is a good trade-off between compute time and
#         accuracy.
#   - alim, blim, clim, dlim - starting bounds for the (a,b,c,d) parameter
#         space.

#' Fit the allele balance model
#'
#' Fits the parameters of the allele balance (AB) Gaussian process model
#' for each chromosome from the germline heterozygous SNPs (training hSNPs)
#' of the single cell. The best fit per chromosome is what
#' [add_ab_fits()] loads.
#'
#' For each chromosome, the training hSNPs are read from the integrated
#' table and downsampled to `n.tiles` non-overlapping tiles of
#' `hsnp.tilesize` consecutive hSNPs, because the likelihood needs the
#' inverse of an hSNP-by-hSNP covariance matrix; the authors found ~200
#' tiles a good trade-off between run time and accuracy. Random
#' (a, b, c, d) parameter sets are then scored by log-likelihood
#' (`logp`). Over `refine.n.steps` steps, the sampled region of parameter
#' space is narrowed around the best samples. The work is done by
#' [abmodel_fit_one_chrom()].
#'
#' Samples are taken in 100 chunks, so `logp.samples.per.step` must be a
#' multiple of 100. In the current code `n.cores` is only printed (set up
#' parallel workers with [future::plan()]), and `refine.top.n` and the
#' starting bounds `alim`, `blim`, `clim` and `dlim` are not passed on: the
#' defaults of [abmodel_fit_one_chrom()] are always used.
#'
#' This takes hours for a human genome; the SCAN2 Snakemake pipeline
#' normally does it.
#'
#' @param object A [SCAN2][SCAN2-class] object. Its single cell name and
#'   genome are used.
#' @param path Path to the integrated table.
#' @param chroms Chromosomes to fit, in the genome's naming style (e.g.
#'   `"22"` for hs37d5, `"chr22"` for hg38). All are checked before any
#'   fitting starts.
#' @param n.cores Number of cores. Currently only printed.
#' @param logp.samples.per.step Number of random parameter sets scored at
#'   each refinement step; a multiple of 100.
#' @param refine.n.steps Number of refinement steps.
#' @param refine.top.n Number of best parameter sets used to narrow the
#'   space. Currently ignored.
#' @param n.tiles Number of hSNP tiles used to approximate the likelihood.
#' @param hsnp.tilesize Number of hSNPs per tile.
#' @param alim,blim,clim,dlim Starting bounds (length-2 vectors) of the
#'   a, b, c and d parameters, on the log10 scale for b and d. Currently
#'   ignored.
#' @return A list named by chromosome. Each element is the fitting record
#'   from [abmodel_fit_one_chrom()]; its `fit` element is a one-row data
#'   frame of the best parameters (`a`, `b`, `c`, `d`, `logp`). `object` is
#'   not changed. An error if a chromosome is not in the genome.
#' @family scan2 objects: building and pipeline steps
#' @template ai-note
#' @export
#' @examples
#' \dontrun{
#' # Slow: scores tens of thousands of parameter sets per chromosome.
#' x <- make_scan(config.path=system.file("extdata", "legacy_tiny_config.yaml", package="scan2"),
#'     single.cell="h25")
#' fits <- compute_ab_fits(x, chroms="22",
#'     path=system.file("extdata", "legacy_tiny_production_integrated_table.tab.gz",
#'         package="scan2"))
#' fits[["22"]]$fit
#' }
setGeneric("compute_ab_fits", function(object, path, chroms, #=1:22,
    n.cores=parallelly::availableCores(),
    logp.samples.per.step=20000, refine.n.steps=4, refine.top.n=50,
    n.tiles=250, hsnp.tilesize=100,
    alim=c(-7, 2), blim=c(2, 4), clim=c(-7, 2), dlim=c(2, 6))
    standardGeneric("compute_ab_fits"))
#' @rdname compute_ab_fits
setMethod("compute_ab_fits", "SCAN2", function(object, path, chroms, #=1:22,
    n.cores=parallelly::availableCores(),
    logp.samples.per.step=20000, refine.n.steps=4, refine.top.n=50,
    n.tiles=250, hsnp.tilesize=100,
    alim=c(-7, 2), blim=c(2, 4), clim=c(-7, 2), dlim=c(2, 6)) 
{
    cat("using", n.cores, "cores\n")
    n.chunks <- 100  # 4*n.cores  # using a multiple of n.cores gives a smoother progress bar
    # using n.cores and ceiling can lead to (very small) differences in number
    # of samples taken, and thus slightly different results. just use a very large
    # number of chunks (like 100)
    if (logp.samples.per.step %% n.chunks != 0)
        stop(sprintf('logp.samples.per.step must be a multiple of n.chunks (%d)', n.chunks))
    samples.per.chunk <- ceiling(logp.samples.per.step / n.chunks)

    # Check all chroms up front so the loop doesn't die after a significant amount of work
    not.in <- chroms[!(chroms %in% seqnames(object@genome.seqinfo))]
    if (length(not.in) > 0) {
        cat("the following chromosomes are not recognized:\n")
        print(not.in)
        cat("valid chromosomes names for genome", object@genome.string, 'are:\n')
        print(seqnames(object@genome.seqinfo))
        stop('invalid chromosomes, see above for details')
    }

    chrom.refine.records <- setNames(lapply(chroms, abmodel_fit_one_chrom,
        path=path, sc.sample=object@single.cell,
        genome.seqinfo=object@genome.seqinfo,
        hsnp.tilesize=hsnp.tilesize, n.tiles=n.tiles,
        refine.n.steps=refine.n.steps, n.chunks=n.chunks,
        n.logp.samples.per.chunk=samples.per.chunk), chroms)

    chrom.refine.records
})



# Actually calculate the AB estimates.
# Currently, computes AB at ALL SITES rather than just somatic candidates.
# This will be useful in the future for mosaics and perhaps for using more
# germline hSNPs to model what somatic mutations should look like.
#
# IMPORTANT: AB estimation benefits greatly from chunking. However,
# AB estimation uses a window of 100kb up and downstream from every site at
# which AB is being estimated. For sites at the edge of each chunk, data
# either upstream or downstream will not be available. To solve this,
# training data must be read in AGAIN with the 100kb flanking regions added.
#
# path - if not NULL, then assumes the file contains already-computed AB
#        estimates in a bgzipped, tabix-indexed file.

#' Estimate the local allele balance at every site
#'
#' Uses the fitted allele balance (AB) model to estimate, at every site in
#' the `@gatk` table, the expected fraction of reads from each haplotype
#' given the nearby germline heterozygous SNPs (training hSNPs). True
#' somatic mutations should have an alt allele fraction consistent with
#' this local allele balance; [compute_models()] tests that.
#'
#' Estimates are made at all sites, not only somatic candidates. The
#' estimate at a site uses training hSNPs up to 100 kb away, so for a
#' chunked object (non-`NULL` `@region`) the training hSNPs are read again
#' from `@integrated.table.path` with flanking regions, widened up to 100 Mb
#' until at least 2 are found. For an object without a region, the training
#' sites already in `@gatk` are used.
#'
#' If `path` is given, precomputed estimates are read from it instead and
#' must match the `@gatk` table row for row.
#'
#' Three columns are added to `@gatk`: `gp.mu`, the Gaussian process mean
#' on the logit scale (the sign says which haplotype is favoured); `gp.sd`,
#' its standard deviation; and `ab = 1/(1 + exp(-gp.mu))`, the allele
#' balance as a fraction in \[0, 1\].
#'
#' @param object A [SCAN2][SCAN2-class] object with `@gatk` and `@ab.fits`
#'   filled ([read_integrated_table()], [add_ab_fits()]).
#' @param path Optional path to a bgzipped, tabix-indexed table of
#'   precomputed estimates with columns `chr`, `pos`, `refnt`, `altnt`,
#'   `gp.mu` and `gp.sd`. `NULL` to compute them.
#' @param quiet If `TRUE`, print no progress messages.
#' @return `object` with the columns added to `@gatk` (by reference) and
#'   `@ab.estimates` set to a data frame with the number of sites. An error
#'   if a required slot is empty, fewer than 2 training hSNPs are found near
#'   a chunk with sites, or the file at `path` does not match.
#' @family scan2 objects: building and pipeline steps
#' @template ai-note
#' @export
#' @examples
#' x <- make_scan(config.path=system.file("extdata", "legacy_tiny_config.yaml", package="scan2"),
#'     single.cell="h25", region=GenomicRanges::GRanges("22:30000000-30199999"))
#' x <- read_integrated_table(x, quiet=TRUE,
#'     path=system.file("extdata", "legacy_tiny_production_integrated_table.tab.gz",
#'         package="scan2"))
#' x <- add_ab_fits(x, path=system.file("extdata", "legacy_tiny_fits.rda", package="scan2"))
#' x <- compute_ab_estimates(x, quiet=TRUE)
#' x@gatk[1:5, .(chr, pos, af, ab, gp.mu, gp.sd)]
setGeneric("compute_ab_estimates", function(object, path=NULL, quiet=FALSE)
    standardGeneric("compute_ab_estimates"))
#' @rdname compute_ab_estimates
setMethod("compute_ab_estimates", "SCAN2", function(object, path=NULL, quiet=FALSE)
{
    check_slots(object, c('gatk', 'ab.fits'))

    if (is.null(path)) {
        training.hsnps <- get_training_sites_for_abmodel(object=object,
            region=object@region, integrated.table.path=object@integrated.table.path, quiet=quiet)

        ab <- compute_ab_given_sites_and_training_data(
            sites=object@gatk[,.(chr,pos,refnt,altnt)],
            training.hsnps=training.hsnps,
            ab.fits=object@ab.fits, quiet=quiet)
    } else {
        ab <- read_tabix_data(path=path, region=object@region, quiet=quiet)
        # Extra sanity test to ensure read-in data matches the table in this object
        if (nrow(ab) != nrow(object@gatk) || any(ab$chr != object@gatk$chr))
            stop('AB estimates file', path, 'does not exactly match internal table chromosomes')
        if (nrow(ab) != nrow(object@gatk) || any(ab$pos != object@gatk$pos))
            stop('AB estimates file', path, 'does not exactly match internal table positions')
        if (nrow(ab) != nrow(object@gatk) || any(ab$refnt != object@gatk$refnt))
            stop('AB estimates file', path, 'does not exactly match internal table refnt')
        if (nrow(ab) != nrow(object@gatk) || any(ab$altnt != object@gatk$altnt))
            stop('AB estimates file', path, 'does not exactly match internal table altnt')
    }

    # Add an extra 'ab' column that transforms gp.mu (-Inf, Inf) -> [0, 1]
    object@gatk[, c('ab', 'gp.mu', 'gp.sd') := 
        list(1/(1+exp(-ab$gp.mu)), ab$gp.mu, ab$gp.sd)]
    object@ab.estimates <- data.frame(sites=nrow(ab))
    object
})



# path - if not NULL, then assumes the file contains already-computed model
#        estimates in a bgzipped, tabix-indexed file.

#' Test every site against the mutation and artifact models
#'
#' Compares the single cell's alt read count at every site with what a true
#' mutation and two kinds of amplification artifact would produce, given the
#' local allele balance from [compute_ab_estimates()]. The p-values and
#' powers are used by [compute_static_filters()] and [compute_fdr()].
#'
#' At each site the AB estimate is first matched to the site: `gp.mu` is
#' given the sign of the haplotype that the site's allele fraction is
#' closer to (negative if `af < 0.5`). [compute_pvs_and_betas()] then
#' computes, from the read count distributions under each model:
#'
#' | Column | Meaning |
#' |---|---|
#' | `abc.pv` | p-value of the alt read count under the true mutation model (allele balance consistency); low values mean the site does not look like a mutation on one haplotype |
#' | `lysis.pv` | p-value under the model of an artifact arising before amplification (e.g. at cell lysis) |
#' | `lysis.beta` | probability that a true mutation would be at least as extreme under the lysis model (power) |
#' | `mda.pv`, `mda.beta` | the same for an artifact arising during amplification |
#'
#' "At least as extreme" means at most as probable, because the
#' distributions are not unimodal. If `path` is given, precomputed values
#' are read from it instead and must match the `@gatk` table row for row.
#'
#' This is the slowest per-site step: a few milliseconds per site.
#'
#' @param object A [SCAN2][SCAN2-class] object with allele balance estimates
#'   ([compute_ab_estimates()]).
#' @param path Optional path to a bgzipped, tabix-indexed table of
#'   precomputed values with columns `chr`, `pos`, `refnt`, `altnt` and the
#'   five columns above. `NULL` to compute them.
#' @param verbose If `TRUE`, show a progress bar.
#' @return `object` with the five columns added to `@gatk` (by reference)
#'   and `@mut.models` set to a data frame with the number of sites. An
#'   error if a required slot is empty or the file at `path` does not
#'   match.
#' @family scan2 objects: building and pipeline steps
#' @template ai-note
#' @export
#' @examples
#' x <- make_scan(config.path=system.file("extdata", "legacy_tiny_config.yaml", package="scan2"),
#'     single.cell="h25", region=GenomicRanges::GRanges("22:30000000-30199999"))
#' x <- read_integrated_table(x, quiet=TRUE,
#'     path=system.file("extdata", "legacy_tiny_production_integrated_table.tab.gz",
#'         package="scan2"))
#' x <- add_ab_fits(x, path=system.file("extdata", "legacy_tiny_fits.rda", package="scan2"))
#' x <- compute_ab_estimates(x, quiet=TRUE)
#' x <- compute_models(x, verbose=FALSE)
#' x@gatk[1:5, .(chr, pos, scalt, dp, abc.pv, lysis.pv, mda.pv)]
setGeneric("compute_models", function(object, path=NULL, verbose=TRUE)
    standardGeneric("compute_models"))
#' @rdname compute_models
setMethod("compute_models", "SCAN2", function(object, path=NULL, verbose=TRUE)
{
    check_slots(object, c('gatk', 'ab.estimates'))

    if (is.null(path)) {
        if (nrow(object@gatk) > 0) {
            matched.gp.mu <- match_ab(af=object@gatk$af, gp.mu=object@gatk$gp.mu)
            pvb <- compute_pvs_and_betas(object@gatk$scalt, object@gatk$dp,
                                        matched.gp.mu, object@gatk$gp.sd, verbose=verbose)
        } else {
            pvb <- data.table(abc.pv=numeric(0), lysis.pv=numeric(0), lysis.beta=numeric(0), mda.pv=numeric(0), mda.beta=numeric(0))
        }
    } else {
        pvb <- read_tabix_data(path=path, region=object@region, quiet=!verbose)
        # Extra sanity test to ensure read-in data matches the table in this object
        if (nrow(pvb) != nrow(object@gatk) || any(pvb$chr != object@gatk$chr))
            stop('model file', path, 'does not exactly match internal table chromosomes')
        if (nrow(pvb) != nrow(object@gatk) || any(pvb$pos != object@gatk$pos))
            stop('model file', path, 'does not exactly match internal table positions')
        if (nrow(pvb) != nrow(object@gatk) || any(pvb$refnt != object@gatk$refnt))
            stop('model file', path, 'does not exactly match internal table refnt')
        if (nrow(pvb) != nrow(object@gatk) || any(pvb$altnt != object@gatk$altnt))
            stop('model file', path, 'does not exactly match internal table altnt')
        pvb <- pvb[,.(abc.pv, lysis.pv, lysis.beta, mda.pv, mda.beta)]
    }

    object@gatk[, c('abc.pv', 'lysis.pv', 'lysis.beta', 'mda.pv', 'mda.beta') := pvb]
    object@mut.models <- data.frame(sites=nrow(pvb))
    object
})


#' Estimate the data for FDR priors
#'
#' Compares the allele fractions of somatic candidates with those of
#' germline heterozygous sites, at each depth, to estimate how many
#' candidates are true mutations and how many are artifacts. These
#' estimates are the priors (`nt`, `na`) that [compute_fdr()] assigns to
#' each site.
#'
#' The comparison is done separately for SNVs and indels by
#' [compute_fdr_prior_data_for_candidates()], with a fixed random seed. It
#' needs all candidates in the analysis, so it must be run on a whole
#' object, not a chunk; a warning is given if the object's `@region` does not
#' cover all analysis regions.
#'
#' Candidates and germline sites are chosen by `mode`:
#' * `"new"`: candidates are sites with `somatic.candidate` that pass the
#'   minimum single cell alt read and depth filters; germline sites are
#'   training sites passing the same filters and the minimum bulk depth.
#'   Each mutation type uses its own filter parameters.
#' * `"legacy"`: reproduces the original SCAN2 selection of candidates by
#'   bulk genotype, bulk alt reads, dbSNP, single cell alt reads and depth
#'   filters. As in the original, the SNV parameters are used for indels
#'   too.
#'
#' @param object A [SCAN2][SCAN2-class] object with static filters computed
#'   ([compute_static_filters()]).
#' @param mode `"legacy"` (the default) or `"new"`; see Details. The SCAN2
#'   pipeline uses `"new"` unless the configuration sets `mimic_legacy`.
#' @param quiet If `TRUE`, print no progress messages.
#' @return `object` with `@fdr.prior.data` set to a list with elements
#'   `snv` and `indel` (the lists returned by
#'   [compute_fdr_prior_data_for_candidates()], including the tables
#'   `nt.tab` and `na.tab` by depth and allele fraction bin) and `mode`. An
#'   error if a required slot is empty or the static filters have not been
#'   computed.
#' @family scan2 objects: building and pipeline steps
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' # data.table::copy() keeps the example object unchanged
#' y <- compute_fdr_prior_data(data.table::copy(x), mode="new", quiet=TRUE)
#' y@fdr.prior.data$snv[c("candidates.used", "hsnps.used", "burden")]
setGeneric("compute_fdr_prior_data", function(object, mode=c('legacy', 'new'), quiet=FALSE)
    standardGeneric("compute_fdr_prior_data"))
#' @rdname compute_fdr_prior_data
setMethod("compute_fdr_prior_data", "SCAN2", function(object, mode=c('legacy', 'new'), quiet=FALSE)
{
    check_slots(object, c('gatk', 'static.filter.params'))
    # ALL candidates must be present for FDR estimation. So this function cannot be applied
    # to a chunked SCAN2 object (these are used for parallelization).
    check_chunked(object, 'compute.fdr.prior must be called on a SCAN2 object containing all sites, not a chunked parallelized object')

    mode <- match.arg(mode)
    if (!('static.filter' %in% colnames(object@gatk)))
        stop('must compute static filters before running compute.fdr.prior.data')

    muttypes <- c('snv', 'indel')
    object@fdr.prior.data <- c(setNames(lapply(muttypes, function(mt) {
        if (mode == 'legacy') {
            # in legacy mode, only candidate sites passing a small set of pre-genotyping
            # crtieria were used. also, notably, indel-specific hard filters (the only one
            # was dp >= 10 instead of dp >= 6) was not used here even though it should've
            # been.
            sfp <- object@static.filter.params[['snv']]
            cand <- object@gatk[
                muttype == mt &
                balt <= sfp$max.bulk.alt &
                bulk.gt == '0/0' &
                dbsnp == '.' &
                scalt >= sfp$min.sc.alt &
                dp >= sfp$min.sc.dp &
                bulk.dp >= sfp$min.bulk.dp &
                (is.na(balt.lowmq) | balt.lowmq <= sfp$max.bulk.alt)]
            hets=object@gatk[muttype == mt & training.site == TRUE & scalt >= sfp$min.sc.alt]
        } else {
            sfp <- object@static.filter.params[[mt]]
            # somatic.candidate already implies many non-single-cell-specific filters
            cand <- object@gatk[muttype == mt & somatic.candidate == TRUE & scalt >= sfp$min.sc.alt & dp >= sfp$min.sc.dp, .(af,dp)]
            # This is not supposed to be a highly filtered list. The filtering
            # should be somewhat equivalent to the pre-filtering steps on somatic
            # mutation candidate sites.
            #
            # Eventually, I think it would make most sense to apply the entire static
            # filter set to both candidates and hets (minus bulk alt filters, which
            # obviously will not work for hets) before computing FDR priors.
            hets <- object@gatk[muttype == mt & training.site == TRUE & scalt >= sfp$min.sc.alt & dp >= sfp$min.sc.dp & bulk.dp >= sfp$min.bulk.dp, .(af,dp)]
        }
    
        compute_fdr_prior_data_for_candidates(candidates=cand, hsnps=hets, random.seed=0, quiet=quiet, legacy=mode == 'legacy')
    }), muttypes), list(mode=mode))

    object
})


#' Compute the false discovery rate at every site
#'
#' Assigns each site an estimated false discovery rate (FDR) for each of
#' the two artifact models: the expected fraction of artifacts among
#' candidate sites with the same depth and allele fraction that would pass
#' at this site's p-value. [call_mutations()] passes sites whose FDRs are
#' below the target.
#'
#' First, the priors `nt` and `na` (relative numbers of true mutations and
#' artifacts) are looked up for every site by depth and allele fraction from
#' `@fdr.prior.data`, using [estimate_fdr_priors()]. Germline training
#' sites get leave-one-out priors that exclude the site itself.
#'
#' The FDRs are then, with `mode`:
#' * `"new"`: at every site,
#'   `lysis.fdr = lysis.pv*na / (lysis.pv*na + lysis.beta*nt)`, and
#'   `mda.fdr` likewise from `mda.pv` and `mda.beta`.
#' * `"legacy"`: the original SCAN2 method, [compute_fdr_legacy()], which
#'   takes the minimum FDR over p-value cutoffs. It is slow, so it is only
#'   computed for resampled training sites and sites close to the original
#'   candidate definition; other sites get `NA`.
#'
#' @param object A [SCAN2][SCAN2-class] object with mutation models
#'   ([compute_models()]) and FDR prior data ([compute_fdr_prior_data()]).
#' @param path Optional path to an `.rda` file containing FDR prior data to
#'   use, for an object whose `@fdr.prior.data` is empty. Omit to use
#'   `@fdr.prior.data`.
#' @param mode `"legacy"` (the default) or `"new"`; see Details. The SCAN2
#'   pipeline uses `"new"` unless the configuration sets `mimic_legacy`.
#' @param quiet If `TRUE`, print no progress messages.
#' @return `object` with columns `nt`, `na`, `lysis.fdr` and `mda.fdr`
#'   added to `@gatk` (by reference) and `@fdr` set to a list with the
#'   number of sites per mutation type (`snv`, `indel`) and `mode`. An
#'   error if a required slot is empty, or if `path` is given but
#'   `@fdr.prior.data` is already filled.
#' @family scan2 objects: building and pipeline steps
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' # data.table::copy() keeps the example object unchanged
#' y <- compute_fdr(data.table::copy(x), mode="new", quiet=TRUE)
#' y@gatk[pass == TRUE | resampled.training.site == TRUE][1:5,
#'     .(chr, pos, muttype, nt, na, lysis.fdr, mda.fdr)]
setGeneric("compute_fdr", function(object, path, mode=c('legacy', 'new'), quiet=FALSE)
    standardGeneric("compute_fdr"))
#' @rdname compute_fdr
setMethod("compute_fdr", "SCAN2", function(object, path, mode=c('legacy', 'new'), quiet=FALSE)
{
    mode <- match.arg(mode)

    check_slots(object, c('gatk', 'ab.estimates', 'mut.models'))

    if (!missing(path) && !is.null(slot(object, 'fdr.prior.data')))
        stop('fdr.prior.data is already loaded; path to new fdr.prior.data would overwrite')

    if (!missing(path))
        object@fdr.prior.data <- get(load(path))

    check_slots(object, 'fdr.prior.data')

    muttypes <- c('snv', 'indel')
    object@fdr <- c(setNames(lapply(muttypes, function(mt) {
        # First use NT/NA tables to assign NT and NA to every site
        object@gatk[muttype == mt, c('nt', 'na') :=
            estimate_fdr_priors(dp=dp, af=af, prior.data=object@fdr.prior.data[[mt]], use.ghet.loo=FALSE)]

        # Re-assign NT/NA values to germline het training sites using a
        # leave-one-out appraoch.
        # Technically this should only be applied to the same sites used
        # as 'hets' in compute_fdr_prior_data_for_candidates(). 
        object@gatk[muttype == mt & training.site == TRUE &
            scalt >= object@static.filter.params[[mt]]$min.sc.alt, c('nt', 'na') :=
                estimate_fdr_priors(dp=dp, af=af, prior.data=object@fdr.prior.data[[mt]], use.ghet.loo=TRUE)]

        # lysis.fdr and mda.fdr represent the false discovery rate of a population of
        # candidate mutation sites with the same DP and VAF as the site in question.
        # Legacy computation finds min FDR over all alphas and is too slow for all sites.
        if (mode == 'legacy') {
            sfp <- object@static.filter.params[['snv']]
            # legacy computed FDR only for (almost) candidate sites and het germline
            # variants chosen for sensitivity calculation
            object@gatk[
                muttype == mt &
                (resampled.training.site |
                    (balt == 0 & bulk.gt == '0/0' &
                     dbsnp == '.' & scalt >= sfp$min.sc.alt &
                     dp >= sfp$min.sc.dp)),
                c('lysis.fdr', 'mda.fdr') := 
                    compute_fdr_legacy(altreads=scalt, dp=dp, gp.mu=match_ab(af=af, gp.mu=gp.mu),
                                       gp.sd=gp.sd, nt=nt, na=na, verbose=!quiet)]
                # legacy did NOT require passing min.bulk.dp or 0 bulk alt reads at low MQ
                #bulk.dp >= object@static.filter.params$min.bulk.dp]
                #(is.na(balt.lowmq) | balt.lowmq == 0)]
            sites <- nrow(object@gatk[
                muttype == mt &
                balt == 0 &
                bulk.gt == '0/0' &
                dbsnp == '.' &
                scalt >= sfp$min.sc.alt &
                dp >= sfp$min.sc.dp])
        } else if (mode == 'new') {
            # Useful hack: when subsetting a data.table (e.g., by muttype==mt above), the
            # simple arithmetic below causes a good deal of memory allocation.  However,
            # there is nothing mutation type-specific about the calculation below, so it
            # is equivalent to just assign to all sites regardless of muttype.
            object@gatk[, c('lysis.fdr', 'mda.fdr') :=
                list(lysis.pv*na / (lysis.pv*na + lysis.beta*nt),
                    mda.pv*na / (mda.pv*na + mda.beta*nt))]
            sites <- object@gatk[, sum(muttype == mt)]
        }
        list(sites=sites)
    }), muttypes), list(mode=mode))

    object
})

# To make MDA data usable, filter out insertions in homopolymers.
# In the future, it will be better to use a more flexible method to remove
# artifacts like this.
mda.indel.artifact.mutsigs <- c(
    # The most obvious artifact (from examining the ID83 spectrum) is 1bp
    # insertions (either type, C or T).
    paste0('1:Ins:C:', 3:5),
    paste0('1:Ins:T:', 3:5),
    # After removing the 1bp insertions, it becomes apparent that 2bp
    # insertions in homopolymers are also frequent in MDA calls, though at
    # MUCH lower levels.  My interpretation is that "2bp" insertions are
    # actually double hits of 1bp insertion artifacts.  When double hits 
    # occur in the same homopolymer run, there is no way to know if the
    # two insertions where adjacent (i.e., a 2bp insertion) or separate.
    #
    # My interpretation is supported by the composition of the "2bp insertions" 
    # when comparing indels from a set of >100 MDA neurons to ~80 PTA neurons.
    # The inserted bases are:
    #
    #   > sort(table(all.passing[amp=='MDA' & mutsig %in% paste0('2:Ins:R:', 2:5) & phenotype=='Control',substr(altnt,2,3)]))
    #   GC CT GA TC GG CC AG GT AC CA TG AT TA AA TT 
    #   2  5  8 11 12 14 15 19 21 30 31 49 63 91 96 
    #   > sort(table(all.passing[amp=='PTA' & mutsig %in% paste0('2:Ins:R:', 2:5) & phenotype=='Control',substr(altnt,2,3)]))
    #   AA AC AG CA GT TC TT GA TA 
    #   1  1  1  1  1  1  4  5  9 
    #
    # As expected, a majority (40%) of 2bp insertions are "AA" or "TT",
    # which are indistinguishable from 2 independent 1bp T insertions, the
    # most prevalent MDA artifact.
    paste0('2:Ins:R:', 2:5)
)

# legacy mode - id.score/hs.score both must be strictly > the id/hs.score.q cutoffs.
#               this was later found to be problematic for non-BWA MEM aligners that
#               generate no such CIGAR ops, causing all points to have the same scores.
#               in that case, allowing >= cutoff effectively disables the filter, which
#               is necessary.

#' Apply the static filters to every site
#'
#' Applies the fixed (static) per-site filters, adding one logical test
#' column per filter to `@gatk` and their conjunction, `static.filter`.
#' [call_mutations()] only passes sites with `static.filter == TRUE`.
#'
#' Thresholds come from `@static.filter.params` (see
#' [parse_static_filter_params()]; change them with
#' [update_static_filter_params()]), separately for SNVs and indels:
#'
#' | Column | Passes when |
#' |---|---|
#' | `cigar.id.test`, `cigar.hs.test` | the site's indel (`id.score`) and clipping (`hs.score`) CIGAR scores are at least the cutoffs in `@excess.cigar.scores` |
#' | `lowmq.test` | bulk alt reads at low mapping quality are missing or at most `max.bulk.alt` |
#' | `dp.test` | single cell depth `>= min.sc.dp` and bulk depth `>= min.bulk.dp` |
#' | `abc.test` | `abc.pv > 0.05`: the alt read count is consistent with the local allele balance |
#' | `min.sc.alt.test` | single cell alt reads `>= min.sc.alt` |
#' | `max.bulk.alt.test` | bulk alt reads `<= max.bulk.alt` |
#' | `max.bulk.af.test` | bulk allele fraction `<= max.bulk.af` (skipped if `NA`) |
#' | `max.bulk.binom.prob.test` | `bulk.binom.prob <= max.bulk.binom.prob` (skipped if `NA`) |
#' | `dbsnp.test` | not in dbSNP, if `exclude.dbsnp` |
#' | `csf.test` | the cross-sample panel filter: if `panel.use`, the site is absent from the panel (and `panel.allow.missing`), or seen in at most `panel.max.unique.donors` donors, or `max.out <= panel.max.out` |
#' | `mda.indel.artifact.test` | for MDA-amplified cells, the indel is not one of the insertion classes typical of MDA artifacts (ID83 classes `1:Ins:C:3-5`, `1:Ins:T:3-5` and `2:Ins:R:2-5`: 1 bp insertions into homopolymers and 2 bp insertions into repeats) |
#'
#' In `mode="legacy"` the CIGAR tests require scores strictly greater than
#' the cutoffs, as the original SCAN2 did. With aligners other than BWA-MEM,
#' which may produce no such CIGAR operations, all scores can be equal and
#' strict tests then fail every site; `"new"` avoids that.
#'
#' @param object A [SCAN2][SCAN2-class] object with mutation models
#'   ([compute_models()]), CIGAR data ([add_cigar_data()]) and CIGAR score
#'   cutoffs ([compute_excess_cigar_scores()]).
#' @param mode `"new"` (the default) or `"legacy"`; see Details.
#' @return `object` with the test columns and `static.filter` added to
#'   `@gatk` (by reference) and `mode` recorded in `@static.filter.params`.
#'   An error if a required slot is empty.
#' @family scan2 objects: building and pipeline steps
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' # data.table::copy() keeps the example object unchanged
#' y <- compute_static_filters(data.table::copy(x))
#' y@gatk[somatic.candidate == TRUE, .N, by=.(muttype, static.filter)]
setGeneric("compute_static_filters", function(object, mode=c('new', 'legacy'))
        standardGeneric("compute_static_filters"))
#' @rdname compute_static_filters
setMethod("compute_static_filters", "SCAN2", function(object, mode=c('new', 'legacy'))
{
    check_slots(object, c('gatk', 'cigar.data', 'mut.models'))
    mode <- match.arg(mode)

    object@static.filter.params$mode <- mode

    for (mt in c('snv', 'indel')) {
        sfp <- object@static.filter.params[[mt]]

        object@gatk[muttype == mt, c("cigar.id.test", "cigar.hs.test",
            "lowmq.test", "dp.test", "abc.test", "min.sc.alt.test", 
            "max.bulk.alt.test", "max.bulk.af.test", "max.bulk.binom.prob.test", 
            "dbsnp.test", "csf.test", 'mda.indel.artifact.test') :=
            list(id.score >= object@excess.cigar.scores[[mt]]$id.score.q,
                hs.score >= object@excess.cigar.scores[[mt]]$hs.score.q,
                is.na(balt.lowmq) | balt.lowmq <= sfp$max.bulk.alt,
                dp >= sfp$min.sc.dp & bulk.dp >= sfp$min.bulk.dp,
                abc.pv > 0.05,
                scalt >= sfp$min.sc.alt,
                balt <= sfp$max.bulk.alt,
                is.na(sfp$max.bulk.af) | bulk.af <= sfp$max.bulk.af,
                is.na(sfp$max.bulk.binom.prob) | bulk.binom.prob <= sfp$max.bulk.binom.prob,
                !sfp$exclude.dbsnp | dbsnp == '.',
                # is.na(unique.donors) - doesn't matter which field we pick from the
                # panel, if the site is missing all should be NA
                !sfp$panel.use | (is.na(unique.donors) & sfp$panel.allow.missing) | unique.donors <= sfp$panel.max.unique.donors | max.out <= sfp$panel.max.out,
                amp(object) != "MDA" | !(mutsig %in% mda.indel.artifact.mutsigs)
                )]

        if (mode == 'legacy') {
            object@gatk[muttype == mt, c('cigar.id.test', 'cigar.hs.test') := 
                list(id.score > object@excess.cigar.scores[[mt]]$id.score.q,
                     hs.score > object@excess.cigar.scores[[mt]]$hs.score.q)]
        }

    }
    object@gatk[, static.filter :=
        cigar.id.test & cigar.hs.test & lowmq.test & dp.test &
        abc.test & min.sc.alt.test & max.bulk.alt.test & max.bulk.af.test & max.bulk.binom.prob.test &
        dbsnp.test & csf.test & mda.indel.artifact.test]
    object
})


# When reading the integrated table: read all metadata columns
# and only the 3 genotype/count columns corresponding to `sample.id`. This can
# save significant memory overhead in large (100+ cell) projects.  This optimized
# reading is handled by read_integrated_table_1sample().
#
# Next, annotate the integrated table with information corresponding to
# `sample.id`. Currently, only computes af, dp and assigns and assigns single cell
# ref/alt read counts to phased haplotypes.
#
# NO LONGER: includes training site definitions (which varies from cell
# to cell depending on whether there is no data at the site in that single cell;
# gt=./.). This is now done in the integrated table because that's where training
# site resampling occurs, so training sites must clearly be decided before that.
# Resampling should occur at the integrated table stage so that a consistent set
# of resampled training sites is used for all samples.
#
# N.B. parsimony phasing (adjust_phase()) used to be called here, but that is not
# a good idea. That should happen in the make_integrated_table pipeline where the
# full single cell+bulk count table is available. Information shared across single
# cells is useful to improve phasing and the final phase decision should be
# consistent across single cells.

#' Read one single cell's sites from the integrated table
#'
#' `read_and_annotate_integrated_table()` reads the integrated table for one
#' single cell and adds that cell's per-site depth, allele fraction and
#' haplotype read counts. It is used by [read_integrated_table()].
#' `read_training_hsnps()` returns only the germline heterozygous SNPs used
#' to train the allele balance model, and is used to fit and apply that
#' model.
#'
#' All site columns are read, but of the per-sample columns only those of
#' `sample.id`, which saves memory in projects with many cells. The columns
#' added are `dp = scalt + scref`, `af = scalt / dp` (`NaN` where `dp` is
#' 0) and `phased.hap1`, `phased.hap2`: the single cell read counts of the
#' two haplotypes, from the phased genotype (`phased.gt`). The table is
#' keyed by `chr`, `pos`, `refnt`, `altnt`, with indexes on `muttype` and
#' `resampled.training.site`.
#'
#' Training sites, resampled training sites and phasing are decided when
#' the integrated table is built, so they are the same for every cell.
#'
#' @param path Path to the bgzipped, tabix-indexed integrated table.
#' @param sample.id Sample name of the single cell.
#' @param region A [GenomicRanges::GRanges] to read, or `NULL` for the whole
#'   table.
#' @param quiet If `TRUE`, print no progress messages.
#' @return A [data.table::data.table], one row per site.
#'   `read_training_hsnps()` returns the rows with `training.site == TRUE`
#'   and `muttype == "snv"`.
#' @family scan2 objects: building and pipeline steps
#' @template ai-note
#' @keywords internal
#' @export
#' @examples
#' int.tab <- system.file("extdata", "legacy_tiny_production_integrated_table.tab.gz",
#'     package="scan2")
#' region <- GenomicRanges::GRanges("22:30000000-30999999")
#' tab <- read_and_annotate_integrated_table(int.tab, sample.id="h25", region=region, quiet=TRUE)
#' tab[1:3, .(chr, pos, muttype, phased.gt, scref, scalt, dp, af, phased.hap1, phased.hap2)]
#' hsnps <- read_training_hsnps(int.tab, sample.id="h25", region=region, quiet=TRUE)
#' nrow(hsnps)
read_and_annotate_integrated_table <- function(path, sample.id, region=NULL, quiet=FALSE) {
    tr <- read_integrated_table_1sample(path, sample.id, region=region, quiet=quiet)
    setindex(tr, resampled.training.site)

    # Add some convenient calculations
    tr[, dp := scalt + scref]
    tr[, af := scalt / dp]
    data.table::setkey(tr, chr, pos, refnt, altnt)
    setindex(tr, muttype) # allow for fast selection of SNVs or indels

    #sc.gt <- tr[[sample.id]]  # the column named after the sample is the GATK GT string for that sample
    #tr[, training.site := (!is.na(phased.gt) & (phased.gt == '1|0' | phased.gt == '0|1')) & sc.gt != './.' & bulk.gt != './.']
    tr[, c('phased.hap1', 'phased.hap2') :=
        list(ifelse(phased.gt == '0|1', scref, scalt),
             ifelse(phased.gt == '0|1', scalt, scref))]
    tr
}


#' @rdname read_and_annotate_integrated_table
#' @export
read_training_hsnps <- function(path, sample.id, region=NULL, quiet=FALSE) {
    read_and_annotate_integrated_table(path=path, sample.id=sample.id, region=region, quiet=quiet)[training.site == TRUE & muttype == 'snv']
}


# After all site-specific information is computed, somatic mutations can
# be called.
#
# Somatic mutation calling involves determining FDR prior distributions
# (which are defined by the set of candidate sites), calculating FDR
# heuristics and finally passing sites based on a set of filters.
#
# The most important thing to note about calling mutations is
# that calls depend on the set of candidate sites defined by static
# filter parameters. That is, if you change something like the minimum alt
# reads per single cell, you will in turn change the set of possible
# candidate sites and need to rerun this function.
#
# N.B. because call.mutations must not be called on chunked SCAN2 objects,
# mode=legacy is not computationally feasible.

#' Call somatic mutations
#'
#' Passes somatic mutations: candidate sites that pass all static filters
#' and whose FDRs under both artifact models are at most `target.fdr`. Also
#' marks which germline training sites would pass the same tests, for
#' estimating sensitivity.
#'
#' Columns added to `@gatk`:
#' * `pass`: `somatic.candidate`, `static.filter`, `lysis.fdr <= target.fdr`
#'   and `mda.fdr <= target.fdr`. Indels are also subject to the
#'   cross-sample checks below.
#' * `training.pass` (training sites only): the CIGAR, depth, allele
#'   balance consistency and minimum alt read tests, and both FDRs at most
#'   `target.fdr`. Bulk, dbSNP, low mapping quality, panel and MDA indel
#'   artifact tests are left out because germline sites fail them by nature.
#' * `rescue.candidate`, `rweight`, `rescue.fdr`, `rescue`: reset to
#'   `FALSE`/`NA`, undoing any earlier signature-based rescue
#'   ([mutsig_rescue()]).
#'
#' Indel calling relies on the cross-sample panel to remove germline and
#' recurrent artifacts, which needs cells from more than one individual. If
#' the panel has only one individual, indels seen in more than one cell are
#' not passed (`suppress.shared.indels`). If it has only one cell (the
#' maximum `unique.cells` is at most 2, because bulks are counted), no
#' indels are passed (`suppress.all.indels`).
#'
#' Calls depend on the candidate set, which the static filter parameters
#' define. After changing them, rerun the steps from
#' [compute_static_filters()] on, or use [update_static_filter_params()].
#' Must be run on a whole object, not a chunk.
#'
#' @param object A [SCAN2][SCAN2-class] object with FDRs computed
#'   ([compute_fdr()]) and CIGAR score cutoffs.
#' @param target.fdr Maximum FDR for a call, for both artifact models.
#' @param quiet Currently unused.
#' @return `object` with the columns added to `@gatk` (by reference) and
#'   `@call.mutations` set to a list: the numbers of passing SNVs and
#'   indels (`snv.pass`, `indel.pass`) and of passing resampled training
#'   sites (`snv.resampled.training.pass`, `indel.resampled.training.pass`),
#'   `target.fdr`, `suppress.shared.indels` and `suppress.all.indels`. An
#'   error if a required slot is empty.
#' @family scan2 objects: building and pipeline steps
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' # data.table::copy() keeps the example object unchanged
#' y <- call_mutations(data.table::copy(x), target.fdr=0.1)
#' str(y@call.mutations)
setGeneric("call_mutations", function(object, target.fdr=0.01, quiet=FALSE)
        standardGeneric("call_mutations"))
#' @rdname call_mutations
setMethod("call_mutations", "SCAN2", function(object, target.fdr=0.01, quiet=FALSE)
{
    check_slots(object, c('gatk', 'static.filter.params', 'mut.models',
                          'excess.cigar.scores', 'fdr.prior.data', 'fdr'))

    # Try to handle indel calling when the cross-sample filter does not meet
    # the usual requirements (>1 unique individual).
    #   1. If there is only one unique individual but several cells from that
    #      individual, then just discard indels shared across cells. With a
    #      few cells present this likely is a decent filter.
    #   2. If there is only one cell from one individual, indel calling should
    #      not be attempted.
    suppress.shared.indels <- max(object@gatk$unique.donors, na.rm=TRUE) == 1
    # <= 2: bulks are actually counted in unique.cells, so the case where
    # there is only one cell from one individual have cause max(unique.cells)=2
    suppress.all.indels <- max(object@gatk$unique.cells, na.rm=TRUE) <= 2

    # Pass somatic mutations
    object@gatk[, pass := somatic.candidate & static.filter == TRUE &
        (muttype == 'snv' | (!suppress.all.indels & (!suppress.shared.indels | unique.cells == 1))) &
        lysis.fdr <= target.fdr & mda.fdr <= target.fdr]

    # Pass germline heterozygous sites using L-O-O for sensitivity estimation
    object@gatk[training.site == TRUE,
        training.pass := 
            # same tests as static.filter EXCEPT:
            #  "lowmq.test"
            #  "max.bulk.alt.test", "max.bulk.af.test", "max.bulk.binom.prob.test", 
            #  "dbsnp.test", "csf.test", 'mda.indel.artifact.test'
            # which mostly will fail at training het germline sites.
            #
            # of particular interest is mda.indel.artifact.test: ~25% of all
            # germline population level indels are in the MDA artifact signature.  if
            # these sites were set to pass=FALSE, it could underestimate the total
            # indel burden if somatic indels are generally NOT in the artifact sig.
            # that, however, will change depending on cell type/condition, so there is
            # no way to know at this point in the pipeline.  the reason for ultimately
            # making this decision is SPATIAL sensitivity: germline indels are rarer than
            # germline SNPs, occurring closer to once per ~10kb rather than once per ~1kb.
            # Thus, we place greater value on the fact that a germline call violating the
            # artifact filter is evidence that SCAN2 is powered to detect indels GENERALLY
            # in the ~10kb region.
            #
            # A better solution for sensitivity calculation would be:
            #   1. fail germline indels that violate the mda filter (set pass=FALSE)
            #   2. followed by an adjustment to sensitivity estimation: downsample
            #      germline indels to match the somatic pass spectrum and calculate
            #      sens.  The problem with this approach is downsampling will fail for
            #      cells with very few somatic indels (some even have 0).  A possible
            #      solution is to do something akin to bootstrapping: downsample the
            #      germline indels to make somatic pass indels 100s or 1000s of times,
            #      calculating a sensitivity each time.  Hopefully that would yield a
            #      stable sens. estimate.
            (cigar.id.test & cigar.hs.test & dp.test & abc.test & min.sc.alt.test) &
            lysis.fdr <= target.fdr & mda.fdr <= target.fdr]

    # Rescue hasn't happened (or if it has, reset it), so introduce the rescue columns
    # to prevent a data.table issue where columns cannot be added to data.tables
    # load()ed from file without a full copy.
    object@gatk[, c('rescue.candidate', 'rweight', 'rescue.fdr', 'rescue') :=
        list(FALSE, NA_real_, NA_real_, FALSE)]


    # NAs are especially present in legacy output where not all sites
    # have CIGAR data, not all sites have FDR values and sites not in
    # the cross sample panel (which were originally removed by merge())
    # may have NAs (though they shouldn't; 0-fills should be used).
    snv.pass <- object@gatk[, sum(muttype == 'snv' & pass == TRUE, na.rm=TRUE)]
    snv.resampled.training.pass <- object@gatk[, sum(muttype == 'snv' & resampled.training.site == TRUE & training.pass == TRUE, na.rm=TRUE)]
    indel.pass <- object@gatk[, sum(muttype == 'indel' & pass == TRUE, na.rm=TRUE)]
    indel.resampled.training.pass <- object@gatk[, sum(muttype == 'indel' & resampled.training.site == TRUE & training.pass == TRUE, na.rm=TRUE)]
    object@call.mutations <- list(
        snv.pass=snv.pass,
        snv.resampled.training.pass=snv.resampled.training.pass,
        indel.pass=indel.pass,
        indel.resampled.training.pass=indel.resampled.training.pass,
        target.fdr=target.fdr,
        suppress.shared.indels=suppress.shared.indels,
        suppress.all.indels=suppress.all.indels)
    object
})


#' Add the depth profile to a SCAN2 object
#'
#' Loads the joint single cell and bulk sequencing depth table, which
#' counts genome positions at each pair of depths. It is used to find the
#' number of base pairs where mutations could be called, for mutation
#' burden ([compute_mutburden()]) and mean coverage.
#'
#' The SCAN2 Snakemake pipeline makes the file with
#' [digest_depth_profile()].
#'
#' @param object A [SCAN2][SCAN2-class] object.
#' @param depth.path Path to an `.rda` file containing three objects:
#'   `dptab`, a table of autosomal positions with single cell depth in rows
#'   and bulk depth in columns; `dptabs.sex`, a list of such tables, one per
#'   sex chromosome; and `clamp.dp`, the depth at which both are capped.
#' @return `object` with `@depth.profile` set to a list of the three. An
#'   error if the file lacks any of them.
#' @family scan2 objects: building and pipeline steps
#' @template ai-note
#' @export
#' @examples
#' x <- make_scan(config.path=system.file("extdata", "legacy_tiny_config.yaml", package="scan2"),
#'     single.cell="h25")
#' x <- add_depth_profile(x,
#'     depth.path=system.file("extdata", "legacy_tiny_sc_dptab.rda", package="scan2"))
#' x@depth.profile$dptab[1:4, 1:4]
#' mean_coverage(x)
setGeneric("add_depth_profile", function(object, depth.path)
        standardGeneric("add_depth_profile"))
#' @rdname add_depth_profile
setMethod("add_depth_profile", "SCAN2", function(object, depth.path) {
    vars <- load(depth.path)  # should contain three objects: dptab, dptabs.sex and clamp.dp
    if (!all(c('dptab', 'dptabs.sex', 'clamp.dp') %in% vars))
        stop('depth.profile RDA file expected to contain dptab, dptabs.sex and clamp.dp objects')

    object@depth.profile <- list(
        dptab=dptab,
        dptabs.sex=dptabs.sex,
        clamp.dp=clamp.dp
    )
    object
})


#' Add binned read counts to a SCAN2 object
#'
#' Loads the number of reads in genomic bins for the single cell and the
#' bulk, with each bin's GC content. Binned counts are used for copy number
#' profiles and to measure amplification uniformity (MAPD; see
#' [summarize_mapd()]).
#'
#' Both count files are read with [read_binned_counts()], which joins them
#' to the GC content table by `chr`, `start` and `end`.
#'
#' @param object A [SCAN2][SCAN2-class] object.
#' @param sc.path,bulk.path Paths to bgzipped, tabix-indexed tables of read
#'   counts per bin for the single cell and the bulk, with columns `chr`,
#'   `start`, `end` and `count`.
#' @param gc.path Path to a bgzipped, tabix-indexed table of the same bins
#'   with columns `chr`, `start`, `end` and `GC`.
#' @return `object` with `@binned.counts` set to a list of two
#'   [data.table::data.table]s, `sc` and `bulk`, with columns `chr`,
#'   `start`, `end`, `count` and `GC`.
#' @family scan2 objects: building and pipeline steps
#' @template ai-note
#' @export
#' @examples
#' x <- make_scan(config.path=system.file("extdata", "legacy_tiny_config.yaml", package="scan2"),
#'     single.cell="h25")
#' x <- add_binned_counts(x,
#'     sc.path=system.file("extdata", "legacy_tiny_sc_binned_counts.tab.gz", package="scan2"),
#'     bulk.path=system.file("extdata", "legacy_tiny_bulk_binned_counts.tab.gz", package="scan2"),
#'     gc.path=system.file("extdata", "legacy_tiny_gc_content_bins.tab.gz", package="scan2"))
#' head(x@binned.counts$sc)
setGeneric("add_binned_counts", function(object, sc.path, bulk.path, gc.path)
        standardGeneric("add_binned_counts"))
#' @rdname add_binned_counts
setMethod("add_binned_counts", "SCAN2", function(object, sc.path, bulk.path, gc.path) {
    object@binned.counts <- list(
        sc=read_binned_counts(bin.path=sc.path, gc.path=gc.path),
        bulk=read_binned_counts(bin.path=bulk.path, gc.path=gc.path)
    )
    object
})


# neighborhood.tiles - calculate a rolling sum of the number of training sites using
#   a window extending `neighborhood.tiles` upstream and downstream of a given tile.
#   The window will be of size 1 (the center window) + 2*neighborhood.tiles.
#   This quantifies how much data is available to the AB model in addition to the
#   standard deviation of the Gaussian process model (gp.sd).
#   For PTA data, covariance analysis suggests most local AB information is within
#   10 kB. Thus, with the default sens.tilewidth=1kb, neighborhood.tiles=10 should
#   be a reasonable default.

#' Add the covariates for spatial sensitivity models
#'
#' Builds the genome-wide table of small tiles (1 kb in the SCAN2 pipeline)
#' used to model how sensitivity to somatic mutations varies along the
#' genome. Each tile gets covariates that affect sensitivity, and counts of
#' germline training sites and somatic calls, which
#' [compute_sensitivity_models()] then models.
#'
#' The tile table is made by joining two precomputed tables: allele
#' balance model covariates (e.g. `gp.mu`, `gp.sd`) and depth covariates
#' (e.g. `mean.sc.dp`, `mean.bulk.dp`). Then, for each sex chromosome of the
#' genome covered by the analysis, a logical column `is.<chrom>` marks its
#' tiles, so sex chromosomes can be modelled with the autosomes despite
#' their different sensitivity.
#'
#' For SNVs and indels, counts per tile are added, prefixed by the mutation
#' type: training sites (`n.training*`), training sites that pass
#' (`n.training.passed*`), somatic calls (`n.calls*`), each split by
#' whether the site is on the more or less amplified allele (`maj`,
#' `min`), and counts over a neighbourhood of `neighborhood.tiles` tiles on
#' each side (`*neighborhood`). The
#' neighbourhood count measures how much nearby data the allele balance
#' model has, beyond what `gp.sd` captures.
#'
#' @param object A [SCAN2][SCAN2-class] object with mutations called
#'   ([call_mutations()]).
#' @param abmodel.covs.path,depth.covs.path Paths to bgzipped,
#'   tabix-indexed tables of allele balance model and depth covariates for
#'   the same tiles, in the same order. Both start with columns `chr`,
#'   `start`, `end`.
#' @param neighborhood.tiles Number of tiles on each side of a tile counted
#'   in its neighbourhood, so the window is `1 + 2*neighborhood.tiles`
#'   tiles. The default of 10 suits 1 kb tiles: for PTA, covariance
#'   analysis suggests most local allele balance information is within
#'   10 kb.
#' @return `object` with `@spatial.sensitivity` set to a list: `data`, the
#'   tile table (a [data.table::data.table]); `tilewidth`, the width of the
#'   first tile; and `neighborhood.tiles`. Results of an earlier
#'   [compute_sensitivity_models()] are discarded.
#' @family scan2 objects: building and pipeline steps
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' y <- add_sensitivity_covariates(x,
#'     abmodel.covs.path=system.file("extdata", "legacy_tiny_abmodel_covariates.tab.gz",
#'         package="scan2"),
#'     depth.covs.path=system.file("extdata", "legacy_tiny_depth_covariates.tab.gz",
#'         package="scan2"))
#' y@spatial.sensitivity$tilewidth
#' y@spatial.sensitivity$data[snv.n.training > 0][1:3]
setGeneric("add_sensitivity_covariates", function(object, abmodel.covs.path, depth.covs.path, neighborhood.tiles=10)
        standardGeneric("add_sensitivity_covariates"))
#' @rdname add_sensitivity_covariates
setMethod("add_sensitivity_covariates", "SCAN2", function(object, abmodel.covs.path, depth.covs.path, neighborhood.tiles=10)
{
    cov.data <- cbind(read_tabix_data(abmodel.covs.path),
        read_tabix_data(depth.covs.path)[,-(1:3)])

    # Add an extra indicator variable for each sex chromosome.  This allows
    # sex chroms to be analyzed along with autosomes despite likely differences
    # in sensitivity.  There is one indicator per sex chrom to reflect:
    #
    #   for females: chrX is diploid and any data on chrY is likely noise
    #   for males: although chrX and chrY are both haploid, chrY seems to
    #       have very serious alignment problems and relatively few het SNPs
    #       to act as training sites.
    for (sex.chrom in get_sex_chroms(object)) {
        cov.data[[paste0('is.', sex.chrom)]] <- cov.data$chr == sex.chrom
    }

    sens.regions <- GenomicRanges::GRanges(seqnames=cov.data$chr,
        ranges=IRanges::IRanges(start=cov.data$start, cov.data$end),
        seqinfo=genome_string_to_seqinfo_object(object@genome.string))

    for (mt in c('snv', 'indel')) {
        cat('Counting germline training', mt, 'sites..\n')
        hets <- count_germline_sites_for_sens(grs=sens.regions,
            sites=object@gatk[training.site == TRUE & muttype == mt],
            seqinfo=genome_string_to_seqinfo_object(object@genome.string),
            neighborhood.tiles=neighborhood.tiles)
        colnames(hets) <- paste0(mt, '.', colnames(hets))
        cov.data <- cbind(cov.data, hets)

        cat('Counting somatic', mt, 'calls..\n')
        calls <- count_somatic_sites_for_sens(grs=sens.regions,
            sites=object@gatk[pass == TRUE & muttype == mt],
            seqinfo=genome_string_to_seqinfo_object(object@genome.string),
            neighborhood.tiles=neighborhood.tiles)
        colnames(calls) <- paste0(mt, '.', colnames(calls))
        cov.data <- cbind(cov.data, calls)
    }

    object@spatial.sensitivity <- list(
        data=cov.data,
        tilewidth=cov.data[1,end-start+1],
        neighborhood.tiles=neighborhood.tiles
    )
    object
})


#' Model spatial sensitivity and estimate burden from it
#'
#' Fits models that predict, for every tile of the genome, the sensitivity
#' to somatic mutations, then uses the predictions to estimate mutation
#' burden. It is the last step of the SCAN2 pipeline and needs the tile
#' table from [add_sensitivity_covariates()].
#'
#' Tiles are split at random into two halves (column `hold.out`, using
#' `seed`); models are fitted on one half so the other can be used to
#' assess them. A standardized log10 single cell depth, `norm.mean.sc.dp`,
#' is added as a covariate. Then one binomial model per mutation type
#' (`snv`, `indel`) and allele (`maj`, `min`) is fitted by
#' [model_somatic_sensitivity()], which adds the predicted sensitivity
#' columns `pred.<muttype>.<allele>` to the tile table. Only the
#' coefficient tables of the models are kept, because the model objects
#' hold copies of the data (about 1 GB each for a human genome).
#'
#' Burdens are then estimated by [estimate_burden_by_spatial_sensitivity()]
#' and summary sensitivities by [somatic_sensitivity()].
#'
#' @param object A [SCAN2][SCAN2-class] object with sensitivity covariates
#'   ([add_sensitivity_covariates()]).
#' @param seed Random seed for the hold-out split.
#' @return `object` with the columns added to the tile table (by reference)
#'   and three elements added to `@spatial.sensitivity`: `models` (the
#'   coefficient tables, named `snv.maj`, `snv.min`, `indel.maj`,
#'   `indel.min`), `somatic.sensitivity` and `burden` (one element per
#'   mutation type).
#' @family scan2 objects: building and pipeline steps
#' @template ai-note
#' @export
#' @examples
#' x <- example_scan2()
#' # data.table::copy() keeps the example object unchanged; the tiny example
#' # data also cause model fitting warnings
#' y <- suppressWarnings(compute_sensitivity_models(data.table::copy(x)))
#' y@spatial.sensitivity$models$snv.maj
#' y@spatial.sensitivity$somatic.sensitivity
setGeneric("compute_sensitivity_models", function(object, seed=0) standardGeneric("compute_sensitivity_models"))
#' @rdname compute_sensitivity_models
setMethod("compute_sensitivity_models", "SCAN2", function(object, seed=0) {
    data <- object@spatial.sensitivity$data

    # Split data into two halves for later hold-out training
    withr::local_seed(seed)
    data[, hold.out := rbinom(nrow(.SD), size=1, prob=1/2)]

    # Standardized Z-score for depth - there is still an issue where depth is generally
    # positively correlated with sensitivity until extremely high depth is reached.
    data[, norm.mean.sc.dp := ifelse(mean.sc.dp==0, NA, log10(mean.sc.dp))]
    data[, norm.mean.sc.dp := (norm.mean.sc.dp - mean(norm.mean.sc.dp, na.rm=TRUE))/sd(norm.mean.sc.dp, na.rm=TRUE)]

    # Each call to model_somatic_sensitivity updates `ret`.
    # IMPORTANT: the returned model objects are HUGE (~1 GB each) because copies
    # of the entire input dataset are retained along with several O(#rows)-sized
    # calculations.  Recomputing these models only takes a few seconds given `ret`,
    # so only record the final coefficients (and the predictions, which are added
    # to `data` by reference).
    cat("Computing models..\n")
    models <- setNames(do.call(c,
        lapply(c('snv', 'indel'), function(muttype)
            lapply(c('maj', 'min'), function(alleletype)
                coef(summary(model_somatic_sensitivity(tiles=data, muttype=muttype, alleletype=alleletype, sex.chroms=get_sex_chroms(object))))
        ))
    ), c('snv.maj', 'snv.min', 'indel.maj', 'indel.min'))

    cat("Inferring burden..\n")
    burdens <- setNames(lapply(c('snv', 'indel'), function(mt)
        estimate_burden_by_spatial_sensitivity(data=data, muttype=mt)),
        c('snv', 'indel'))

    cat("Summarizing..\n")
    ss <- somatic_sensitivity(data=data)

    object@spatial.sensitivity$models <- models
    object@spatial.sensitivity$somatic.sensitivity <- ss
    object@spatial.sensitivity$burden <- burdens

    object
})
