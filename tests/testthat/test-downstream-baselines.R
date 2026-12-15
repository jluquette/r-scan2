# Comparison of what users get from a finished SCAN2 object (production mode)
# with a recorded baseline: the summary object, write_vcf()'s table, every
# accessor on the object and on its summary (with each value of its
# enumerated arguments; errors are recorded too), and AB model fits for one
# chromosome. See helper-scan2.R. Recorded on x86-64 by
# data-raw/test_baselines/record_test_baselines.R; exact on the recording
# platform, testthat's default tolerance elsewhere.

expect_matches_downstream_baseline <- function(test.data) {
    path <- downstream_baseline_path(test.data)
    if (!file.exists(path))
        testthat::skip(paste("no baseline recorded:", path))
    baseline <- readRDS(path)
    exact <- identical(attr(baseline, "test.platform"), test_platform())
    tol <- if (exact) 0 else testthat::testthat_tolerance()
    x <- downstream_outputs(test.data)
    expect_setequal(names(x), names(baseline))
    for (part in setdiff(names(baseline), "summary"))
        expect_equal(x[[part]], baseline[[part]], tolerance=tol,
            label=paste("new", part), expected.label=paste("baseline", part))
    for (s in methods::slotNames(baseline$summary))
        expect_equal(methods::slot(x$summary, s), methods::slot(baseline$summary, s), tolerance=tol,
            label=paste0("new summary @", s), expected.label=paste0("baseline summary @", s))
}

for (test.data in c("legacy_tiny", "legacy_chr22", "hg38_tiny")) {
    local({
        td <- test.data
        test_that(sprintf("%s downstream outputs match their baseline", td), {
            skip_on_cran()
            if (td == "legacy_chr22") skip_if_no_chr22()
            skip_if_not_x86_64()
            expect_matches_downstream_baseline(td)
        })
    })
}
