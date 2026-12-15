# Comparison of what users get from a finished SCAN2 object (production mode)
# with a recorded baseline: the summary object, write_vcf()'s table, every
# accessor on the object and on its summary (with each value of its
# enumerated arguments; errors are recorded too), and AB model fits for one
# chromosome. See helper-scan2.R. Recorded on x86-64 by
# data-raw/test_baselines/record_test_baselines.R; exact on the recording
# platform, testthat's default tolerance elsewhere.
#
# Elsewhere, as in test-baselines.R, some values are left out because a
# difference in the last digits of a model fit changes them by more than any
# tolerance:
# - abc.pv, which jumps when a tied outcome is or is not counted (see
#   test-baselines.R), in every table and list that carries it;
# - write_vcf()'s table, which is formatted text (-0.0000 vs 0.0000);
# - quantized columns (raw bytes) of the summary, such as predicted
#   sensitivities, where a tiny difference can cross a rounding step.
# GRanges are always compared as tables (see comparable_slot()).

# GRanges as tables: Bioconductor releases differ in their S4 class metadata.
granges_as_tables <- function(x) {
    if (methods::is(x, "GRanges"))
        return(list(ranges=as.data.frame(x), seqinfo=as.data.frame(GenomeInfoDb::seqinfo(x))))
    if (methods::is(x, "Seqinfo"))
        return(as.data.frame(x))
    if (is.list(x) && !is.data.frame(x) && length(x)) x[] <- lapply(x, granges_as_tables)
    x
}

drop_platform_dependent <- function(x) {
    if (is.data.frame(x)) {
        drop <- names(x)[names(x) == "abc.pv" | vapply(x, is.raw, logical(1))]
        if (length(drop)) {
            x <- data.table::copy(data.table::as.data.table(x))
            x[, (drop) := NULL]
        }
        return(x)
    }
    if (is.list(x) && length(x)) {
        x <- x[names(x) != "abc.pv" | is.null(names(x))]
        x[] <- lapply(x, drop_platform_dependent)
    }
    x
}

comparable_downstream <- function(x, exact) {
    for (s in methods::slotNames(x$summary))
        methods::slot(x$summary, s, check=FALSE) <- granges_as_tables(methods::slot(x$summary, s))
    if (!exact) {
        x$vcf <- NULL
        x[c("accessors.object", "accessors.summary")] <-
            lapply(x[c("accessors.object", "accessors.summary")], drop_platform_dependent)
        for (s in methods::slotNames(x$summary))
            methods::slot(x$summary, s, check=FALSE) <- drop_platform_dependent(methods::slot(x$summary, s))
    }
    x
}

expect_matches_downstream_baseline <- function(test.data) {
    path <- downstream_baseline_path(test.data)
    if (!file.exists(path))
        testthat::skip(paste("no baseline recorded:", path))
    baseline <- readRDS(path)
    exact <- identical(attr(baseline, "test.platform"), test_platform())
    tol <- if (exact) 0 else testthat::testthat_tolerance()
    x <- comparable_downstream(downstream_outputs(test.data), exact)
    baseline <- comparable_downstream(baseline, exact)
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
