# Shared helpers for the scan2 test suite.
#
# Environment variables:
#   SCAN2_TEST_CORES   number of future workers for pipeline runs
#                      (default: all available cores but one)
#   SCAN2_TEST_CHR22   set to "true" to also run the legacy_chr22 tests
#                      (about 2 minutes on 10 cores)
#   SCAN2_TEST_REBUILD set to "true" to also test integrated table building
#                      (on in CI)

# The legacy statistics lysis.fdr, mda.fdr and abc.pv depend on the platform:
# they are chosen by exact comparisons of floating-point sums, and R
# accumulates sums in long double, which is 80-bit on x86-64 but 64-bit on
# arm64. Baselines were recorded on x86-64 (see data-raw/test_baselines/).
is_x86_64 <- function() identical(R.version$arch, "x86_64")

skip_if_not_x86_64 <- function()
    testthat::skip_if_not(is_x86_64(),
        "baselines and legacy FDRs are exact only on x86-64 (arm64 rounds sums differently)")

# covr instruments every function body, so tests that read bodies do not apply
skip_if_covr <- function()
    testthat::skip_if(identical(Sys.getenv("R_COVR"), "true"), "reads function bodies, which covr rewrites")

env_true <- function(var) identical(tolower(Sys.getenv(var)), "true")

skip_if_no_rebuild <- function()
    testthat::skip_if_not(env_true("SCAN2_TEST_REBUILD"),
        "integrated table building is tested only when SCAN2_TEST_REBUILD=true")

skip_if_no_chr22 <- function()
    testthat::skip_if_not(env_true("SCAN2_TEST_CHR22"),
        "legacy_chr22 tests run only when SCAN2_TEST_CHR22=true")

test_cores <- function()
    as.integer(Sys.getenv("SCAN2_TEST_CORES",
        max(1L, as.integer(parallelly::availableCores()) - 1L)))

# Warnings that the legacy test sets always produce (the last two
# come from count-model glm fits on chr22). Anything else still reaches testthat.
expected_warning <- function(w) {
    any(vapply(c("resampled germline sites were detected",
                 "glm.fit: algorithm did not converge",
                 "glm.fit: fitted probabilities numerically 0 or 1 occurred",
                 "prediction from rank-deficient fit",
                 "glm.fit: fitted rates numerically 0 occurred",
                 "iteration limit reached"),
        grepl, logical(1), x=conditionMessage(w), fixed=TRUE))
}

# Pipeline runs are slow, so each (test set, mode, rebuild) runs once per
# test session and is shared by all test files. By default the prebuilt
# integrated tables in inst/extdata are used (legacy and production mode each
# have one); rebuild=TRUE builds the table from the raw test data.
.scan2_test_runs <- new.env(parent=emptyenv())

run_testpipe <- function(test.data, legacy, rebuild=FALSE) {
    key <- paste(test.data, if (legacy) "legacy" else "production",
        if (rebuild) "rebuild" else "prebuilt", sep="_")
    if (is.null(.scan2_test_runs[[key]])) {
        old.plan <- future::plan()
        on.exit(future::plan(old.plan), add=TRUE)
        t0 <- proc.time()[["elapsed"]]
        utils::capture.output(
            x <- withCallingHandlers(
                testpipe(test.data=test.data, legacy=legacy, n.cores=test_cores(),
                    rebuild.integrated.table=rebuild),
                warning=function(w) if (expected_warning(w)) invokeRestart("muffleWarning")))
        # Written to stderr, so it shows in the test log without being captured above.
        cat(sprintf("\n[timing] %s: %.1f min on %d workers\n", key,
            (proc.time()[["elapsed"]] - t0)/60, test_cores()), file=stderr())
        .scan2_test_runs[[key]] <- x
    }
    .scan2_test_runs[[key]]
}

baseline_path <- function(test.data, legacy)
    testthat::test_path("baselines",
        paste0(test.data, "_", if (legacy) "legacy" else "production", ".rds"))

# The whole SCAN2 object is compared, except the package version string.
strip_for_baseline <- function(x) {
    x@package.version <- "baseline"
    x
}

# What floating-point results depend on: R build, R version, BLAS and LAPACK.
# Baselines store the signature of the platform that recorded them; results
# are compared exactly only on that platform.
test_platform <- function() {
    c(platform=R.version$platform,
      R=paste(R.version$major, R.version$minor, sep="."),
      BLAS=basename(extSoftVersion()[["BLAS"]]),
      LAPACK=basename(La_library()))
}

# A slot's value in a form that compares by content. GRanges are reduced to
# their ranges and seqinfo tables: Bioconductor releases differ in the S4
# class metadata of Seqinfo, which would otherwise make equal regions differ.
comparable_slot <- function(x, s) {
    v <- methods::slot(x, s)
    if (methods::is(v, "GRanges"))
        v <- list(ranges=as.data.frame(v),
            seqinfo=as.data.frame(GenomeInfoDb::seqinfo(v)))
    v
}


# Downstream outputs: what users get from a finished SCAN2 object. Recorded
# in the "downstream" baselines (production mode) next to the whole-object
# baselines, so Phase 11 changes are checked against everything a user sees,
# not only the pipeline's object.

# Accessor calls, each with every value of its enumerated arguments. Each
# runs on the SCAN2 object and on its summary; an error is part of the
# recorded behavior, so its message is kept in place of the value. Each runs
# with the seed fixed (see downstream_outputs()). shared()
# compares samples, so it has only a method for lists and is not called here.
accessor_calls <- function() {
    calls <- list(
        name=list(), amp=list(), bulk=list(), sex=list(), config=list(),
        target_fdr=list(), dp_distn=list(), gc_bias=list(), callstats=list(),
        mnv=list())
    for (f in c("dptab", "analyzable_basepairs"))
        for (v in c(FALSE, TRUE)) calls[[paste0(f, "|sex=", v)]] <- list(include.sex.chroms=v)
    add <- function(f, arg, values, extra=list(), suffix="")
        for (v in values) calls[[paste0(f, "|", arg, "=", v, suffix)]] <<- c(stats::setNames(list(v), arg), extra)
    add("abmodel_cov", "type", c("fit", "neighbor", "neighbor.corrected", "all"))
    add("ab_fits", "type", c("chromosome", "mean"))
    add("dat", "type", c("filtered", "shared"))
    add("rescued", "muttype", c("both", "snv", "indel"))
    add("rescue_candidates", "muttype", c("both", "snv", "indel"))
    add("all_calls", "muttype", c("both", "snv", "indel"))
    add("training", "muttype", c("both", "snv", "indel"))
    add("mutburden", "muttype", c("both", "snv", "indel"))
    add("ab_distn", "type", c("af", "ab"))
    add("mapd", "type", c("curve", "canonical"))
    add("mutsig", "sigtype", c("sbs96", "id83"))
    add("mutsig", "sigtype", c("sbs96", "id83"), extra=list(fraction=TRUE), suffix="|fraction")
    for (mt in c("both", "snv", "indel")) for (pt in c("vafbased", "rescued", "any")) for (cm in c(FALSE, TRUE))
        calls[[sprintf("passing|muttype=%s|passtype=%s|combine.mnv=%s", mt, pt, cm)]] <-
            list(muttype=mt, passtype=pt, combine.mnv=cm)
    for (ty in c("cnv", "ratio.gcnorm", "ratio", "count")) for (al in c("pos", "gc"))
        calls[[sprintf("binned_counts|type=%s|along=%s", ty, al)]] <- list(type=ty, along=al)
    calls
}

# On a full SCAN2 object, dat() and training() return subsets of @gatk, whose
# values the whole-object baselines already hold; for those only the selection
# (columns and the keys of the rows) is recorded.
run_accessors <- function(x) {
    calls <- accessor_calls()
    selection.only <- methods::is(x, "SCAN2")
    stats::setNames(lapply(names(calls), function(nm) {
        fname <- sub("\\|.*", "", nm)
        v <- withr::with_seed(1, tryCatch(suppressWarnings(do.call(getExportedValue("scan2", fname), c(list(x), calls[[nm]]))),
            error=function(e) structure(conditionMessage(e), class="recorded_error")))
        if (selection.only && fname %in% c("dat", "training") && data.table::is.data.table(v))
            v <- list(columns=colnames(v), rows=v[, .(chr, pos, refnt, altnt)])
        v
    }), names(calls))
}

# Raw vectors in a summary are compressed data.tables; compare their contents
# so a change of compression library is not a difference.
decompress_all <- function(x) {
    if (is.raw(x)) return(scan2::decompress_dt(x))
    if (is.list(x) && !is.data.frame(x) && length(x)) x[] <- lapply(x, decompress_all)
    x
}

comparable_summary <- function(s) {
    s@package.version <- "baseline"
    for (sl in methods::slotNames(s))
        methods::slot(s, sl) <- decompress_all(methods::slot(s, sl))
    s
}

# AB model fits for one chromosome of the test set, with settings small
# enough for the test suite (about 3 s on legacy_tiny). Fitting is
# seeded and gives identical results with any number of workers.
ab_fits_for_test <- function(test.data) {
    f <- function(...) system.file("extdata", paste0(test.data, "_", ...), package="scan2")
    cfg <- yaml::read_yaml(f("config.yaml"))
    cfg$mimic_legacy <- FALSE
    cf <- tempfile(fileext=".yaml")
    yaml::write_yaml(cfg, cf)
    obj <- scan2::make_scan(config.path=cf, single.cell="h25")
    utils::capture.output(fits <- suppressWarnings(scan2::compute_ab_fits(obj,
        path=f("production_integrated_table.tab.gz"),
        chroms=if (test.data == "hg38_tiny") "chr22" else "22", n.cores=1,
        logp.samples.per.step=1000, refine.n.steps=2, refine.top.n=10, n.tiles=20,
        mode="legacy")))
    fits
}

.scan2_downstream <- new.env(parent=emptyenv())

downstream_outputs <- function(test.data) {
    if (is.null(.scan2_downstream[[test.data]])) {
        x <- run_testpipe(test.data, legacy=FALSE)
        # summary() and abmodel_cov(type="neighbor.corrected") simulate with
        # the global RNG, unseeded (approx_abmodel_covariance(); bug list), so
        # the seed is fixed here.
        utils::capture.output(s <- withr::with_seed(1, suppressWarnings(summary(x))))
        .scan2_downstream[[test.data]] <- list(
            summary=comparable_summary(s),
            vcf=suppressWarnings(scan2::write_vcf(x, file=NULL)),
            accessors.object=run_accessors(x),
            accessors.summary=run_accessors(s),
            ab.fits=ab_fits_for_test(test.data))
    }
    .scan2_downstream[[test.data]]
}

downstream_baseline_path <- function(test.data)
    testthat::test_path("baselines", paste0(test.data, "_production_downstream.rds"))
