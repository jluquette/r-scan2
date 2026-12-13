# Shared helpers for the scan2 test suite.
#
# Environment variables:
#   SCAN2_TEST_CORES   number of future workers for pipeline runs
#                      (default: all available cores but one)
#   SCAN2_TEST_CHR22   set to "true" to also run the legacy_chr22 tests
#                      (about 2 minutes on 10 cores)
#   SCAN2_TEST_REBUILD set to "true" to also test integrated table building
#                      (needs the hs37d5 and UCSC hg38 BSgenomes and
#                      SigProfilerMatrixGenerator with its GRCh37 and GRCh38
#                      references; to run in CI from plan Phase 9)

# The legacy statistics lysis.fdr, mda.fdr and abc.pv depend on the platform:
# they are chosen by exact comparisons of floating-point sums, and R
# accumulates sums in long double, which is 80-bit on x86-64 but 64-bit on
# arm64. Baselines were recorded on x86-64 (see data-raw/test_baselines/).
is_x86_64 <- function() identical(R.version$arch, "x86_64")

skip_if_not_x86_64 <- function()
    testthat::skip_if_not(is_x86_64(),
        "baselines and legacy FDRs are exact only on x86-64 (arm64 rounds sums differently)")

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
