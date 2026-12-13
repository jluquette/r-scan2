# Shared helpers for the scan2 test suite.
#
# Environment variables:
#   SCAN2_TEST_CORES   number of future workers for pipeline runs
#                      (default: all available cores but one)
#   SCAN2_TEST_CHR22   set to "true" to also run the legacy_chr22 tests
#                      (about 2 minutes on 10 cores)

# The legacy statistics lysis.fdr, mda.fdr and abc.pv depend on the platform:
# they are chosen by exact comparisons of floating-point sums, and R
# accumulates sums in long double, which is 80-bit on x86-64 but 64-bit on
# arm64. Baselines were recorded on x86-64 (see data-raw/test_baselines/).
is_x86_64 <- function() identical(R.version$arch, "x86_64")

skip_if_not_x86_64 <- function()
    testthat::skip_if_not(is_x86_64(),
        "baselines and legacy FDRs are exact only on x86-64 (arm64 rounds sums differently)")

skip_if_no_chr22 <- function()
    testthat::skip_if_not(identical(tolower(Sys.getenv("SCAN2_TEST_CHR22")), "true"),
        "legacy_chr22 tests run only when SCAN2_TEST_CHR22=true")

test_cores <- function()
    as.integer(Sys.getenv("SCAN2_TEST_CORES",
        max(1L, as.integer(parallelly::availableCores()) - 1L)))

# Warnings that the small legacy test sets always produce. Anything else
# still reaches testthat.
expected_warning <- function(w) {
    any(vapply(c("resampled germline sites were detected",
                 "glm.fit: algorithm did not converge",
                 "glm.fit: fitted probabilities numerically 0 or 1 occurred",
                 "prediction from rank-deficient fit"),
        grepl, logical(1), x=conditionMessage(w), fixed=TRUE))
}

# Pipeline runs are slow, so each (test set, mode) runs once per test session
# and is shared by all test files.
.scan2_test_runs <- new.env(parent=emptyenv())

run_testpipe <- function(test.data, legacy) {
    key <- paste(test.data, if (legacy) "legacy" else "production", sep="_")
    if (is.null(.scan2_test_runs[[key]])) {
        old.plan <- future::plan()
        on.exit(future::plan(old.plan), add=TRUE)
        utils::capture.output(
            x <- withCallingHandlers(
                # Legacy mode uses the prebuilt integrated table; production
                # mode must rebuild it, which also tests table integration.
                testpipe(test.data=test.data, legacy=legacy, n.cores=test_cores(),
                    rebuild.integrated.table=!legacy),
                warning=function(w) if (expected_warning(w)) invokeRestart("muffleWarning")))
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
