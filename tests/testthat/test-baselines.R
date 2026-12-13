# Exact comparison of the whole SCAN2 object with a recorded baseline, in
# legacy and production (mimic_legacy: false) modes. Baselines are recorded
# on x86-64 by data-raw/test_baselines/record_test_baselines.R; re-record
# them only for intended changes to results.
#
# expect_equal(tolerance=0) compares values exactly; identical() cannot be
# used because data.tables carry internal pointers that differ between runs.

expect_matches_baseline <- function(test.data, legacy) {
    path <- baseline_path(test.data, legacy)
    if (!file.exists(path))
        testthat::skip(paste("no baseline recorded:", path))
    baseline <- readRDS(path)
    x <- strip_for_baseline(run_testpipe(test.data, legacy=legacy))
    for (s in methods::slotNames(baseline))
        expect_equal(methods::slot(x, s), methods::slot(baseline, s), tolerance=0,
            label=paste0("new @", s), expected.label=paste0("baseline @", s))
}

test_that("legacy_tiny, legacy mode, matches its baseline exactly", {
    skip_on_cran()
    skip_if_not_x86_64()
    expect_matches_baseline("legacy_tiny", legacy=TRUE)
})

test_that("legacy_tiny, production mode, matches its baseline exactly", {
    skip_on_cran()
    skip_if_not_x86_64()
    expect_matches_baseline("legacy_tiny", legacy=FALSE)
})

test_that("legacy_chr22, legacy mode, matches its baseline exactly", {
    skip_on_cran()
    skip_if_no_chr22()
    skip_if_not_x86_64()
    expect_matches_baseline("legacy_chr22", legacy=TRUE)
})

test_that("legacy_chr22, production mode, matches its baseline exactly", {
    skip_on_cran()
    skip_if_no_chr22()
    skip_if_not_x86_64()
    expect_matches_baseline("legacy_chr22", legacy=FALSE)
})
