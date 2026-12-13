# Comparison of the whole SCAN2 object with a recorded baseline, in legacy
# and production (mimic_legacy: false) modes, from the prebuilt integrated
# tables; with SCAN2_TEST_REBUILD=true, also from tables rebuilt from the raw
# test data, which must give the same result. Baselines are recorded on
# x86-64 by data-raw/test_baselines/record_test_baselines.R; re-record them
# only for intended changes to results.
#
# On the platform that recorded the baseline (see test_platform()) values
# must match exactly. Elsewhere, BLAS, libm and R versions change the last
# digits of model fits, so testthat's default tolerance (about 1.5e-8,
# relative) is used. expect_equal(tolerance=0) compares values exactly;
# identical() cannot be used because data.tables carry internal pointers
# that differ between runs.
#
# abc.pv is left out of the comparison across platforms: it sums the
# probabilities of all outcomes "<=" the observed one, and the mutation model
# has many outcomes whose probabilities are equal in exact arithmetic, so a
# 1e-9 difference in the model decides whether a tied outcome is counted and
# abc.pv jumps (0.5 vs 1.0 on Ubuntu). Phase 7 makes that comparison
# tie-aware; on the recording platform abc.pv is still compared exactly.
#
# The spatial sensitivity model coefficient tables (spatial.sensitivity$models)
# are also left out across platforms. The tiny test sets have too little data
# for these glm fits: some coefficients run off toward infinity (an intercept
# of -27,460 with standard error 2.3e6) and stop wherever the fit gives up,
# which differs between machines by about 5e-7. The sensitivities and
# burdens computed from the fits are still compared. Phase 7 makes the code
# recognize fits that did not converge, and these tables come back then.

expect_matches_baseline <- function(test.data, legacy, rebuild=FALSE) {
    path <- baseline_path(test.data, legacy)
    if (!file.exists(path))
        testthat::skip(paste("no baseline recorded:", path))
    baseline <- readRDS(path)
    recorded.on <- attr(baseline, "test.platform")
    exact <- identical(recorded.on, test_platform())
    tol <- if (exact) 0 else testthat::testthat_tolerance()
    x <- strip_for_baseline(run_testpipe(test.data, legacy=legacy, rebuild=rebuild))
    if (!exact) {
        x@gatk <- x@gatk[, !"abc.pv"]
        baseline@gatk <- baseline@gatk[, !"abc.pv"]
        x@spatial.sensitivity$models <- NULL
        baseline@spatial.sensitivity$models <- NULL
    }
    for (s in methods::slotNames(baseline))
        expect_equal(comparable_slot(x, s), comparable_slot(baseline, s), tolerance=tol,
            label=paste0("new @", s),
            expected.label=paste0("baseline @", s, if (exact) " (exact)" else " (tolerance)"))
}

test_that("legacy_tiny, legacy mode, matches its baseline", {
    skip_on_cran()
    skip_if_not_x86_64()
    expect_matches_baseline("legacy_tiny", legacy=TRUE)
})

test_that("legacy_tiny, production mode, matches its baseline", {
    skip_on_cran()
    skip_if_not_x86_64()
    expect_matches_baseline("legacy_tiny", legacy=FALSE)
})

test_that("legacy_chr22, legacy mode, matches its baseline", {
    skip_on_cran()
    skip_if_no_chr22()
    skip_if_not_x86_64()
    expect_matches_baseline("legacy_chr22", legacy=TRUE)
})

test_that("legacy_chr22, production mode, matches its baseline", {
    skip_on_cran()
    skip_if_no_chr22()
    skip_if_not_x86_64()
    expect_matches_baseline("legacy_chr22", legacy=FALSE)
})

# hg38_tiny exercises the hg38 code paths (chr-prefixed contigs, the hg38
# genome object). It comes from a parklab/SCAN2 run on the same cells
# realigned to hg38 and has no original SCAN-SNV calls, so the baseline is
# its only check.
test_that("hg38_tiny, legacy mode, matches its baseline", {
    skip_on_cran()
    skip_if_not_x86_64()
    expect_matches_baseline("hg38_tiny", legacy=TRUE)
})

test_that("hg38_tiny, production mode, matches its baseline", {
    skip_on_cran()
    skip_if_not_x86_64()
    expect_matches_baseline("hg38_tiny", legacy=FALSE)
})

for (test.data in c("legacy_tiny", "legacy_chr22", "hg38_tiny")) {
    for (legacy in c(TRUE, FALSE)) {
        local({
            td <- test.data; lg <- legacy
            test_that(sprintf("%s, %s mode, rebuilt integrated table matches the baseline",
                    td, if (lg) "legacy" else "production"), {
                skip_on_cran()
                skip_if_no_rebuild()
                if (td == "legacy_chr22") skip_if_no_chr22()
                skip_if_not_x86_64()
                expect_matches_baseline(td, legacy=lg, rebuild=TRUE)
            })
        })
    }
}
