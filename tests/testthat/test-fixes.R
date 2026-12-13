# Unit tests for bugs fixed during the modernization (plan Phases 1-3).

test_that("summary tables round-trip through qs2", {
    dt <- data.table::data.table(chr=c("1", "22"), pos=c(10L, 20L), af=c(0.25, 0.5))
    m <- matrix(1:6, 2)
    for (x in list(dt, m)) {
        raw <- scan2:::compress.dt(x)
        expect_type(raw, "raw")
        expect_false(scan2:::is.qs.legacy(raw))
        expect_equal(scan2:::decompress.dt(raw), x)
    }
    # already-(de)compressed inputs pass through unchanged
    expect_identical(scan2:::decompress.dt(dt), dt)
    raw <- scan2:::compress.dt(dt)
    expect_identical(scan2:::compress.dt(raw), raw)
})

test_that("pre-2.0 summaries compressed with qs are recognized", {
    # first bytes of qs::qserialize() output; qs2 output starts 0B 0E 0A C1
    legacy.header <- as.raw(c(0x0b, 0x0e, 0x0a, 0x0c, 0x00, 0x00, 0x00, 0x00))
    expect_true(scan2:::is.qs.legacy(legacy.header))
    expect_false(scan2:::is.qs.legacy(as.raw(c(0x0b, 0x0e))))
})

test_that("pre-2.0 summaries are read with qs when it is installed", {
    skip_if_not_installed("qs")
    dt <- data.table::data.table(a=1:3, b=c("x", "y", "z"))
    raw <- qs::qserialize(dt)
    expect_true(scan2:::is.qs.legacy(raw))
    expect_equal(scan2:::decompress.dt(raw), dt)
})

test_that("pre-2.0 summaries without qs installed give an actionable error", {
    local_mocked_bindings(has.qs=function() FALSE)
    legacy.header <- as.raw(c(0x0b, 0x0e, 0x0a, 0x0c, 0x00, 0x00, 0x00, 0x00))
    expect_error(scan2:::decompress.dt(legacy.header), "summarize_object.R")
    expect_error(scan2:::decompress.dt(legacy.header), "r-qs")
})

test_that("single.thread.blas() limits OpenMP threads and restores them on exit", {
    old <- RhpcBLASctl::omp_get_max_threads()
    skip_if(is.na(old) || old < 1, "OpenMP thread count unavailable")
    RhpcBLASctl::omp_set_num_threads(2)
    on.exit(RhpcBLASctl::omp_set_num_threads(old), add=TRUE)
    f <- function() {
        scan2:::single.thread.blas(quiet=TRUE)
        RhpcBLASctl::omp_get_max_threads()
    }
    expect_equal(f(), 1)
    expect_equal(RhpcBLASctl::omp_get_max_threads(), 2)
})

test_that("test.tol() reports failures without crashing", {
    # used to crash: sprintf() got the tolerance (a double) for %d
    out <- capture.output(r <- scan2:::test.tol(c(1, 2, NA), c(1, 3, NA), "x"))
    expect_equal(r$nfail, 1)
    expect_match(paste(out, collapse="\n"), "FAILED equality w/tolerance=1e-06 (1 sites)", fixed=TRUE)
    out <- capture.output(r <- scan2:::test.equal(1:3, 1:2, "len"))
    expect_true(is.na(r$nfail))
})

test_that("tabix files are read from paths containing spaces", {
    src <- system.file("extdata", "legacy_tiny_gc_content_bins.tab.gz", package="scan2")
    skip_if(src == "", "test data not installed")
    dir <- file.path(withr::local_tempdir(), "dir with spaces")
    dir.create(dir)
    file.copy(c(src, paste0(src, ".tbi")), dir)
    path <- file.path(dir, basename(src))
    region <- GenomicRanges::GRanges("22", IRanges::IRanges(30000000, 30999999))
    x <- scan2:::read.tabix.data(path, region=region)
    expect_gt(nrow(x), 0)
})

test_that("write.integrated.table() overwrites when asked", {
    dir <- withr::local_tempdir()
    # integrated tables start chr, pos, dbsnp, refnt, altnt (tabix VCF preset)
    tab <- data.table::data.table(chr=c("22", "22"), pos=c(100L, 200L), dbsnp=".",
        refnt=c("A", "C"), altnt=c("G", "T"))
    out <- file.path(dir, "t.tab"); out.gz <- paste0(out, ".gz")
    scan2:::write.integrated.table(data.table::copy(tab), out, out.gz)
    expect_error(scan2:::write.integrated.table(data.table::copy(tab), out, out.gz), "already exists")
    expect_no_error(scan2:::write.integrated.table(data.table::copy(tab), out, out.gz, overwrite=TRUE))
    expect_true(file.exists(paste0(out.gz, ".tbi")))
})

test_that("make.scan() falls back to UNKNOWN amplification", {
    cfg <- yaml::read_yaml(system.file("extdata", "legacy_tiny_config.yaml", package="scan2"))
    cfg$amplification <- NULL
    path <- withr::local_tempfile(fileext=".yaml")
    yaml::write_yaml(cfg, path)
    x <- make.scan(single.cell="h25", config.path=path)
    expect_equal(x@amplification, "UNKNOWN")
})

test_that("get.gbp.by.genome() warns for unsupported genomes", {
    x <- make.scan(config.path=system.file("extdata", "legacy_tiny_config.yaml", package="scan2"))
    expect_equal(get.gbp.by.genome(x), 5.845001134)
    x@genome.string <- "unsupported"
    expect_warning(expect_warning(expect_warning(gbp <- get.gbp.by.genome(x),
        "not yet implemented"), "placeholder"), "DO NOT USE")
    expect_equal(gbp, -1)
})

test_that("a missing BSgenome package gives a clear error", {
    skip_if(requireNamespace("BSgenome.Mmusculus.UCSC.mm10", quietly=TRUE), "mm10 installed")
    expect_error(scan2:::genome.string.to.bsgenome.object("mm10"), "BSgenome.Mmusculus.UCSC.mm10")
})
