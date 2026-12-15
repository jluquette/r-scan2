# Unit tests for bugs fixed during the modernization (plan Phases 1-3).

test_that("summary tables round-trip through qs2", {
    dt <- data.table::data.table(chr=c("1", "22"), pos=c(10L, 20L), af=c(0.25, 0.5))
    m <- matrix(1:6, 2)
    for (x in list(dt, m)) {
        raw <- scan2:::compress_dt(x)
        expect_type(raw, "raw")
        expect_false(scan2:::is_qs_legacy(raw))
        expect_equal(scan2:::decompress_dt(raw), x)
    }
    # already-(de)compressed inputs pass through unchanged
    expect_identical(scan2:::decompress_dt(dt), dt)
    raw <- scan2:::compress_dt(dt)
    expect_identical(scan2:::compress_dt(raw), raw)
})

test_that("pre-2.0 summaries compressed with qs are recognized", {
    # first bytes of qs::qserialize() output; qs2 output starts 0B 0E 0A C1
    legacy.header <- as.raw(c(0x0b, 0x0e, 0x0a, 0x0c, 0x00, 0x00, 0x00, 0x00))
    expect_true(scan2:::is_qs_legacy(legacy.header))
    expect_false(scan2:::is_qs_legacy(as.raw(c(0x0b, 0x0e))))
})

test_that("pre-2.0 summaries are read with qs when it is installed", {
    skip_if_not_installed("qs")
    dt <- data.table::data.table(a=1:3, b=c("x", "y", "z"))
    raw <- qs::qserialize(dt)
    expect_true(scan2:::is_qs_legacy(raw))
    expect_equal(scan2:::decompress_dt(raw), dt)
})

test_that("pre-2.0 summaries without qs installed give an actionable error", {
    local_mocked_bindings(has_qs=function() FALSE)
    legacy.header <- as.raw(c(0x0b, 0x0e, 0x0a, 0x0c, 0x00, 0x00, 0x00, 0x00))
    expect_error(scan2:::decompress_dt(legacy.header), "summarize_object.R")
    expect_error(scan2:::decompress_dt(legacy.header), "r-qs")
})

test_that("single.thread.blas() limits OpenMP threads and restores them on exit", {
    old <- RhpcBLASctl::omp_get_max_threads()
    skip_if(is.na(old) || old < 1, "OpenMP thread count unavailable")
    RhpcBLASctl::omp_set_num_threads(2)
    on.exit(RhpcBLASctl::omp_set_num_threads(old), add=TRUE)
    f <- function() {
        scan2:::single_thread_blas(quiet=TRUE)
        RhpcBLASctl::omp_get_max_threads()
    }
    expect_equal(f(), 1)
    expect_equal(RhpcBLASctl::omp_get_max_threads(), 2)
})

test_that("test.tol() reports failures without crashing", {
    # used to crash: sprintf() got the tolerance (a double) for %d
    out <- capture.output(r <- scan2:::test_tol(c(1, 2, NA), c(1, 3, NA), "x"))
    expect_equal(r$nfail, 1)
    expect_match(paste(out, collapse="\n"), "FAILED equality w/tolerance=1e-06 (1 sites)", fixed=TRUE)
    out <- capture.output(r <- scan2:::test_equal(1:3, 1:2, "len"))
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
    x <- scan2:::read_tabix_data(path, region=region)
    expect_gt(nrow(x), 0)
})

test_that("write.integrated.table() overwrites when asked", {
    dir <- withr::local_tempdir()
    # integrated tables start chr, pos, dbsnp, refnt, altnt (tabix VCF preset)
    tab <- data.table::data.table(chr=c("22", "22"), pos=c(100L, 200L), dbsnp=".",
        refnt=c("A", "C"), altnt=c("G", "T"))
    out <- file.path(dir, "t.tab"); out.gz <- paste0(out, ".gz")
    scan2:::write_integrated_table(data.table::copy(tab), out, out.gz)
    expect_error(scan2:::write_integrated_table(data.table::copy(tab), out, out.gz), "already exists")
    expect_no_error(scan2:::write_integrated_table(data.table::copy(tab), out, out.gz, overwrite=TRUE))
    expect_true(file.exists(paste0(out.gz, ".tbi")))
})

test_that("make.scan() falls back to UNKNOWN amplification", {
    cfg <- yaml::read_yaml(system.file("extdata", "legacy_tiny_config.yaml", package="scan2"))
    cfg$amplification <- NULL
    path <- withr::local_tempfile(fileext=".yaml")
    yaml::write_yaml(cfg, path)
    x <- make_scan(single.cell="h25", config.path=path)
    expect_equal(x@amplification, "UNKNOWN")
})

test_that("get.gbp.by.genome() warns for unsupported genomes", {
    x <- make_scan(config.path=system.file("extdata", "legacy_tiny_config.yaml", package="scan2"))
    expect_equal(get_gbp_by_genome(x), 5.845001134)
    x@genome.string <- "unsupported"
    expect_warning(expect_warning(expect_warning(gbp <- get_gbp_by_genome(x),
        "not yet implemented"), "placeholder"), "DO NOT USE")
    expect_equal(gbp, -1)
})

test_that("bcftools +mutsigs labels convert to scan2's", {
    expect_equal(scan2:::mutsig_from_plugin(c("G[C>T]T", "A[T>G]C", "1_Del_C_0", "5_Ins_R_5",
            "3_Del_M_1", "1:Del:T:5", ".", NA)),
        c("GCT:C>T", "ATC:T>G", "1:Del:C:0", "5:Ins:R:5", "3:Del:M:1", "1:Del:T:5", NA, NA))
    # every channel converts to a level of sbs96() or id83()
    sbs <- levels(sbs96(c()))
    plugin.sbs <- paste0(substr(sbs, 1, 1), "[", substr(sbs, 5, 7), "]", substr(sbs, 3, 3))
    expect_equal(scan2:::mutsig_from_plugin(plugin.sbs), sbs)
    id <- levels(id83(c()))
    expect_equal(scan2:::mutsig_from_plugin(gsub(":", "_", id, fixed=TRUE)), id)
})

test_that("annotate_gatk() needs the mutsig column", {
    gatk <- data.table::data.table(chr="22", pos=1L, dbsnp=".", refnt="A", altnt="C")
    expect_error(annotate_gatk(gatk), "no mutsig column")
    gatk[, mutsig := "A[T>G]C"]
    annotate_gatk(gatk)
    expect_equal(colnames(gatk), c("chr", "pos", "dbsnp", "refnt", "altnt", "muttype", "mutsig"))
    expect_equal(gatk$mutsig, "ATC:T>G")
})

test_that("VCF contig order covers every hs37d5 contig", {
    contigs <- scan2:::genome_string_to_contigs("hs37d5")
    expect_length(contigs, 86)
    expect_false(anyDuplicated(contigs) > 0)
    expect_equal(contigs[1:25], c(1:22, "X", "Y", "MT"))
    expect_equal(contigs[84:86], c("GL000192.1", "NC_007605", "hs37d5"))
    expect_equal(contigs[26:27], c("GL000207.1", "GL000226.1"))
    expect_equal(scan2:::genome_string_to_contigs("hg38"),
        GenomeInfoDb::seqnames(genome_string_to_seqinfo_object("hg38")))
})

test_that("write_vcf() sorts rows in hs37d5 contig order", {
    s <- example_scan2(summary=TRUE)
    gatktab <- data.table::copy(dat(s))
    gatktab[1, chr := "hs37d5"]
    gatktab[2, chr := "1"]
    v <- write_vcf(s, file=NULL, gatktab=gatktab)
    expect_false(anyNA(v$chr))
    expect_equal(as.character(v$chr[1]), "1")
    expect_equal(as.character(v$chr[nrow(v)]), "hs37d5")
    expect_equal(levels(v$chr), scan2:::genome_string_to_contigs("hs37d5"))
})

test_that("permutation generation stops with a clear error", {
    expect_error(make_snv_perms_helper(), "rewritten outside scan2")
    expect_error(make_indel_perms_helper(), "rewritten outside scan2")
})

test_that("summarizing mutation calls leaves the object unchanged when preserve.object=TRUE", {
    skip_on_cran()
    x <- run_testpipe("legacy_tiny", legacy=FALSE)
    gatk.before <- data.table::copy(x@gatk)
    params.before <- x@static.filter.params
    # A small grid keeps this fast; the bug did not depend on the grid's size.
    # max.bulk.alt=1 makes burden estimates invalid, which is warned about.
    utils::capture.output(s <- withCallingHandlers(
        scan2:::summarize_call_mutations_and_mutburden(x,
            params.to.test=list(min.sc.dp=c(6, 10), max.bulk.alt=0:1),
            target.fdrs=c(0.01, 0.1), preserve.object=TRUE, quiet=TRUE),
        warning=function(w) if (expected_warning(w) ||
            grepl("burdens will be estimated, but they are invalid", conditionMessage(w), fixed=TRUE))
            invokeRestart("muffleWarning")))
    expect_identical(x@gatk, gatk.before)
    expect_identical(x@static.filter.params, params.before)
    # one row per parameter set, target FDR and mutation type (snv, indel)
    expect_equal(nrow(s$metrics), 4 * 2 * 2)
})

test_that("segment_cbs() passes each preset's undo.splits to DNAcopy::segment()", {
    # The garvin preset's undo.splits='none' used to be replaced by "sdundo".
    seen <- character(0)
    local_mocked_bindings(genome_string_to_tiling=function(genome.string, group)
        GenomicRanges::GRanges(if (group == "auto") "1" else "X", IRanges::IRanges(1, 2)))
    local_mocked_bindings(segment=function(x, ..., undo.splits) {
        seen <<- c(seen, undo.splits)
        stop("segment called")
    }, .package="DNAcopy")
    bc <- data.table::data.table(chr="1", start=seq(1, by=1000, length.out=20),
        ratio.gcnorm=rep(c(0.9, 1.1), 10))
    for (m in c("baslan", "baslan_mod", "garvin"))
        expect_error(segment_cbs(data.table::copy(bc), "hs37d5", method=m), "segment called")
    expect_equal(seen, c("sdundo", "sdundo", "none"))
})

test_that("list methods accept lists of SCAN2 or summary.SCAN2 objects only", {
    check <- scan2:::check_scan2_list
    s <- methods::new("SCAN2")
    smry <- methods::new("summary.SCAN2")
    expect_silent(check(list(s, s)))
    expect_silent(check(list(smry, smry)))
    # Subclasses are SCAN2 objects too.
    methods::setClass("SCAN2_test_subclass", contains="SCAN2", where=environment())
    expect_silent(check(list(methods::new("SCAN2_test_subclass"))))
    expect_error(check(list()), "non-empty list")
    expect_error(check(list(s, smry)), "non-empty list")
    expect_error(check(list(s, data.table::data.table(a=1))), "non-empty list")
})
