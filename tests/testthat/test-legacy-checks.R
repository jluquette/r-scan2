# Compares legacy_tiny, run in legacy mode, with the output of legacy
# SCAN-SNV: the 87 checks of test.output(). These tests are interim; they
# will be retired once the new regression framework (plan Phase 10) is in place.

platform_dependent <- c("lysis.fdr", "mda.fdr")

legacy_check_results <- function() {
    x <- run_testpipe("legacy_tiny", legacy=TRUE)
    res <- NULL
    utils::capture.output(res <- test.output(x, verbose=FALSE))
    res
}

expect_check_passes <- function(r) {
    testthat::expect(isTRUE(r$nfail == 0),
        sprintf("%s %s: %s sites differ from legacy SCAN-SNV. %s",
            r$muttype, r$test, r$nfail, r$detail))
}

test_that("legacy_tiny runs all 87 legacy checks", {
    skip_on_cran()
    res <- legacy_check_results()
    expect_equal(nrow(res), 87)
    expect_equal(as.vector(table(res$muttype)[c("snv", "indel")]), c(40, 47))
})

test_that("legacy_tiny matches legacy SCAN-SNV (platform-independent checks)", {
    skip_on_cran()
    res <- legacy_check_results()
    res <- res[!(res$test %in% platform_dependent), ]
    for (i in seq_len(nrow(res)))
        expect_check_passes(res[i, ])
})

test_that("legacy_tiny matches legacy SCAN-SNV (lysis.fdr, mda.fdr)", {
    skip_on_cran()
    skip_if_not_x86_64()
    res <- legacy_check_results()
    res <- res[res$test %in% platform_dependent, ]
    expect_equal(nrow(res), 4)
    for (i in seq_len(nrow(res)))
        expect_check_passes(res[i, ])
})
