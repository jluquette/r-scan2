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

test_that("estimate_somatic_burden_r()'s diagnostic plot runs", {
    skip_if_covr()  # reads function bodies, which covr rewrites
    # sim() is defined inside estimate_somatic_burden_r(), the R version of
    # the simulations; evaluate its definition
    stmts <- as.list(body(estimate_somatic_burden_r))[-1]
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
    sfp <- x@static.filter.params$snv
    # positions 1-5 at exactly both minimums, 6 one short in the single cell,
    # 7-10 one short in the bulk: only 1-5 are callable
    m <- data.frame(chr='22', pos=1:10,
        hunamp=c(rep(sfp$min.bulk.dp, 6), rep(sfp$min.bulk.dp - 1, 4)),
        h25=c(rep(sfp$min.sc.dp, 5), sfp$min.sc.dp - 1, rep(sfp$min.sc.dp, 4)), stringsAsFactors=FALSE)
    d <- withr::local_tempdir()
    txt <- file.path(d, 'joint_depth_matrix.tab')
    writeLines(paste(c('#chr', 'pos', 'hunamp', 'h25'), collapse='\t'), txt)
    data.table::fwrite(m, txt, sep='\t', append=TRUE, col.names=FALSE)
    gz <- Rsamtools::bgzip(txt, paste0(txt, '.gz'))
    Rsamtools::indexTabix(gz, format='vcf')
    capture.output(r <- make_callable_regions(x, matrix.path=gz,
        grs.for.parallelization=GenomicRanges::GRanges("22:1-100"), report.mem=FALSE))
    expect_equal(r$min.sc.dp, sfp$min.sc.dp)
    expect_equal(r$min.bulk.dp, sfp$min.bulk.dp)
    expect_equal(r$sc.sample, "h25")
    expect_identical(as.character(r$regions), "22:1-5")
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

with_null_device <- function(code) {
    pdf(NULL)
    on.exit(dev.off(), add=TRUE)
    force(code)
}

test_that("plot_region() works by chrom and position with unequal flanks", {
    x <- run_testpipe("legacy_tiny", legacy=FALSE)
    pos <- x@gatk[training.site == TRUE][10]$pos
    expect_no_error(with_null_device(capture.output(
        plot_region(x, chrom=x@gatk$chr[1], position=pos, upstream=2e4, downstream=1e4))))
})

test_that("plot_sbs96() titles unnamed input without error", {
    expect_no_error(with_null_device(plot_sbs96(c("ACA:C>A", "ACA:C>A", "TCT:C>T"))))
})

test_that("plot_sensitivity_covs() on a SCAN2 object asks for covs", {
    x <- run_testpipe("legacy_tiny", legacy=FALSE)
    expect_error(plot_sensitivity_covs(x), "covs must be given")
})

test_that("target FDR plots draw one line per min.sc.dp and max.bulk.alt", {
    tab <- data.table::CJ(min.sc.dp=c(6L, 10L), max.bulk.alt=0:1, target.fdr=c(0.001, 0.01, 0.1))
    tab[, burden := seq_len(.N)]
    with_null_device({
        plot(1, xlim=c(0.001, 0.1), ylim=c(0, 12), log='x')
        expect_equal(scan2:::lines_by_param_set(tab[, .(target.fdr, burden, min.sc.dp, max.bulk.alt)]), 4)
        expect_no_error(helper_plot_mutburden(tab, selected.fdr=0.01))
    })
})

test_that("binned count ratios plot copy number 0 without NaN warnings", {
    bc <- data.table::data.table(chr=rep(c("1", "2"), each=5), ratio=c(1, 0.9, 1.1, 0.5, 0, 1, 1, 1.2, 0.8, 1),
        garvin.seg.integer=c(2, 2, 2, 1, 0, 2, 2, 3, 2, 2))
    expect_no_warning(with_null_device(helper_plot_binned_counts(bc, sample.name="c1", type="ratio")))
})

test_that("canonical MAPD plot works for one cell", {
    expect_no_error(with_null_device(helper_plot_mapd(c(cell1=0.12), type="canonical")))
})

test_that("dat() replaces data() and no longer masks utils::data()", {
    expect_false(exists("data", envir=asNamespace("scan2"), inherits=FALSE))
    s <- example_scan2(summary=TRUE)
    expect_s3_class(dat(s), "data.table")
    expect_true(exists("dat", envir=asNamespace("scan2"), inherits=FALSE))
})

test_that("dat(), training() and dptab() have list methods", {
    s <- example_scan2(summary=TRUE)
    l <- list(s, s)
    expect_equal(nrow(dat(l)), 2*nrow(dat(s)))
    expect_equal(nrow(dat(l, type="shared")), 2*nrow(dat(s, type="shared")))
    expect_equal(nrow(training(l, muttype="snv")), 2*nrow(training(s, muttype="snv")))
    tabs <- dptab(l)
    expect_length(tabs, 2)
    expect_equal(tabs[[1]], dptab(s))
})

test_that("mean_coverage() passes include.sex.chroms on for lists", {
    s <- example_scan2(summary=TRUE)
    local_mocked_bindings(
        dptab=function(x, include.sex.chroms=FALSE) include.sex.chroms,
        helper_mean_coverage=function(x, dptab) dptab)
    expect_true(mean_coverage(list(s), include.sex.chroms=TRUE)[[1]])
})

test_that("write_integrated_table() names the compressed table after out.tab", {
    expect_identical(formals(write_integrated_table)$out.tab.gz, quote(paste0(out.tab, '.gz')))
})

test_that("functions that returned through an assignment now return visibly", {
    skip_if_covr()  # reads function bodies, which covr rewrites
    last_expr <- function(f) { b <- body(f); b[[length(b)]] }
    expect_identical(last_expr(make_summary_scan2), as.name("summary.object"))
    expect_false(identical(last_expr(process_binned_counts)[[1]], as.name("<-")))
    expect_false(identical(last_expr(make_permuted_mutations)[[1]], as.name("<-")))
})

test_that("combine_permutations() warns about duplicate seeds", {
    future::plan(future::sequential)
    d <- withr::local_tempdir()
    write_perm <- function(name, seed) {
        permdata <- list(seeds.used=seed, muts=data.frame(sample=name, chr="22", stringsAsFactors=FALSE),
            perms=list(data.frame(chr="22", pos=17000000L, mutsig="ACA:C>A", stringsAsFactors=FALSE)))
        f <- file.path(d, paste0(name, ".rda"))
        save(permdata, file=f)
        f
    }
    files <- c(write_perm("a", 11), write_perm("b", 11))
    expect_warning(capture.output(suppressMessages(
        try(combine_permutations(files, genome.string="hs37d5", report.mem=FALSE), silent=TRUE))),
        "duplicate seeds")
    files <- c(write_perm("c", 11), write_perm("e", 12))
    expect_no_warning(capture.output(suppressMessages(
        try(combine_permutations(files, genome.string="hs37d5", report.mem=FALSE), silent=TRUE))),
        message="duplicate seeds")
})

test_that("check_slots() names current functions", {
    x <- new("SCAN2")
    out <- capture.output(try(check_slots(x, c("gatk", "ab.estimates", "static.filter.params"), abort=TRUE), silent=TRUE))
    expect_match(out, "read_integrated_table()", fixed=TRUE, all=FALSE)
    expect_match(out, "compute_ab_estimates()", fixed=TRUE, all=FALSE)
    expect_match(out, "compute_static_filters()", fixed=TRUE, all=FALSE)
    expect_false(any(grepl("[a-z]\\.[a-z]+\\(\\)", out)))
})

test_that("the VCF header says ABC is a -log10 p-value", {
    x <- run_testpipe("legacy_tiny", legacy=FALSE)
    ref <- withr::local_tempfile(fileext=".fa")
    writeLines("22\t51304566\t4\t60\t61", paste0(ref, ".fai"))
    h <- helper_vcf_header(x, ref.genome=ref)
    expect_match(grep("ID=ABC", h, value=TRUE), "-log10 p-value", fixed=TRUE)
})

test_that("compute_mapds() leaves its input unchanged", {
    s <- example_scan2(summary=TRUE)
    bc <- data.table::copy(s@binned.counts$sc)[, .(chr, start, end, count, GC)]
    before <- data.table::copy(bc)
    m <- compute_mapds(bc, nbins.max=4)
    expect_identical(bc, before)
    expect_equal(nrow(m), 3)
})
