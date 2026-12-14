# Unit tests for bugs fixed in plan Phase 8 (fixes that keep computed output).

fresh_scan <- function()
    make_scan(config.path=system.file("extdata", "legacy_tiny_config.yaml", package="scan2"),
        single.cell="h25")

test_that("show() works on a fresh SCAN2 object", {
    x <- fresh_scan()
    out <- capture.output(show(x))
    expect_true(any(grepl("AB model parameters: (no data)", out, fixed=TRUE)))
})

test_that("summarize_ab_fits() handles an object without AB model fits", {
    x <- fresh_scan()
    expect_equal(summarize_ab_fits(x, quiet=TRUE)$message, "AB model fit not computed")
})

test_that("validity checks accept a real SCAN2 object and reject a malformed one", {
    x <- readRDS(baseline_path("legacy_tiny", legacy=FALSE))
    expect_true(validObject(x))
    x@ab.fits <- x@ab.fits[, c("a", "b")]
    expect_error(validObject(x), "@ab.fits is improperly formatted")
})

test_that("show() prints a summary object", {
    s <- methods::new("summary.SCAN2", genome.string="hs37d5", single.cell="cell1",
        bulk="bulk1", sex="female", amplification="MDA",
        gatk.calls=data.table::data.table(muttype=c("snv", "snv", "indel"),
            pass=c(TRUE, FALSE, TRUE), rescue=c(FALSE, TRUE, FALSE)))
    out <- capture.output(show(s))
    expect_true(any(grepl("Single cell ID: cell1", out, fixed=TRUE)))
    expect_true(any(grepl("snv:   VAF-based: 1, rescued: 1", out, fixed=TRUE)))
    expect_true(any(grepl("indel: VAF-based: 1, rescued: 0", out, fixed=TRUE)))
})

test_that("load_summary() returns NULL with a warning for one non-summary file", {
    f <- tempfile(fileext=".rda")
    not.a.summary <- 1:3
    save(not.a.summary, file=f)
    expect_warning(r <- load_summary(f, quiet=TRUE), "non-summary.SCAN2")
    expect_null(r)
})

test_that("estimate_somatic_burden()'s diagnostic plot runs", {
    # sim() is defined inside estimate_somatic_burden(); evaluate its definition
    stmts <- as.list(body(estimate_somatic_burden))[-1]
    is.sim <- vapply(stmts, function(st) is.call(st) && identical(st[[2]], as.name("sim")), logical(1))
    e <- new.env(parent=asNamespace("scan2"))
    eval(stmts[[which(is.sim)]], e)
    g <- c(1, 5, 20, 40, 20, 5, 1) * 10
    s <- c(30, 20, 10, 8, 4, 1, 0)
    pdf(NULL)
    on.exit(dev.off(), add=TRUE)
    set.seed(1)
    r1 <- e$sim(5, g=g, s=s, diagnose=TRUE)
    set.seed(1)
    r2 <- e$sim(5, g=g, s=s, diagnose=FALSE)
    expect_identical(r1, r2)
})

test_that("make_callable_regions() uses the object's depth minimums", {
    x <- fresh_scan()
    local_mocked_bindings(compute_callable_region=function(path, sc.sample, bulk.sample,
            min.sc.dp, min.bulk.dp, region, quiet)
        GenomicRanges::GRanges(paste0(sc.sample, ":", min.sc.dp, "-", min.bulk.dp)))
    old.plan <- future::plan(future::sequential)
    on.exit(future::plan(old.plan), add=TRUE)
    capture.output(r <- make_callable_regions(x, matrix.path="unused",
        grs.for.parallelization=GenomicRanges::GRanges("22:1-100"), report.mem=FALSE))
    sfp <- x@static.filter.params$snv
    expect_equal(r$min.sc.dp, sfp$min.sc.dp)
    expect_equal(r$min.bulk.dp, sfp$min.bulk.dp)
    expect_equal(r$sc.sample, "h25")
    expect_equal(as.character(GenomicRanges::seqnames(r$regions)), "h25")
})

test_that("helper_plot_mutburden() draws empty axes when no burden is finite", {
    tab <- data.table::data.table(target.fdr=c(0.001, 0.01, 0.1), burden=NA_real_)
    pdf(NULL)
    on.exit(dev.off(), add=TRUE)
    expect_no_error(helper_plot_mutburden(tab, selected.fdr=0.01))
})

test_that("write_vcf() explains a missing reference", {
    x <- fresh_scan()
    expect_error(helper_vcf_header(x, ref.genome=NULL), "no 'ref' entry")
})
