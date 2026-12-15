# Minimal-input unit tests: CIGAR scores (cigar.R), depth (depth.R), copy
# number (binned_counts.R), phasing and germline neighbors (routines.R) and
# genome tiling (genomes.R). They pin CURRENT behavior on degenerate inputs;
# see test-unit-fdr.R.

dt <- data.table::data.table

test_that("cigar_emp_score() at depth 0 and with no data", {
    future::plan(future::sequential)
    training <- dt(id.score.x=c(0, 0.1, 0.2), id.score.y=c(0, 0.1, 0.3))
    test <- dt(id.score.x=c(0.1, NaN, 0.1), id.score.y=c(0.1, NaN, 0.1),
        dp.cigars=c(10, 0, 10), dp.cigars.bulk=c(10, 10, 0))
    # new mode: single cell or bulk depth 0 scores 0
    expect_equal(scan2:::cigar_emp_score(training, test, "id", quiet=TRUE), c(2/3, 0, 0))
    # legacy mode: depth 0 not caught; the NaN scores give NaN
    expect_equal(scan2:::cigar_emp_score(training, test, "id", legacy=TRUE, quiet=TRUE), c(2/3, NaN, 2/3))
    expect_identical(scan2:::cigar_emp_score(training, test[0], "id", quiet=TRUE), numeric(0))
    # empty training set: NaN for every site (legacy)
    expect_true(all(is.nan(scan2:::cigar_emp_score(training[0], test, "id", legacy=TRUE, quiet=TRUE))))
})

test_that("compute_cigar_scores() divides by depth without a guard", {
    cd <- dt(ID.cigars=c(1, 0), HS.cigars=c(0, 4), dp.cigars=c(0, 20),
        ID.cigars.bulk=c(0, 0), HS.cigars.bulk=c(0, 1), dp.cigars.bulk=c(40, 0))
    compute_cigar_scores(cd)
    expect_equal(cd$id.score.y, c(Inf, 0))   # 1/0
    expect_equal(cd$hs.score.y, c(NaN, 0.2)) # 0/0
    expect_equal(cd$hs.score.x, c(0, Inf))
})

test_that("helper_mean_coverage() is NaN for an empty depth table", {
    m <- function(v) matrix(v, 3, 3, dimnames=list(0:2, 0:2))
    expect_true(all(is.nan(scan2:::helper_mean_coverage(NULL, m(0)))))
    expect_equal(unname(scan2:::helper_mean_coverage(NULL, m(c(1, 0, 0, 0, 1, 0, 0, 0, 2)))), c(1.25, 1.25))
})

test_that("compute_mapd() is NA for fewer than 2 bins", {
    expect_true(is.na(compute_mapd(1)))
    expect_true(is.na(compute_mapd(numeric(0))))
    expect_equal(compute_mapd(c(1, 2, 4)), 1)
})

test_that("gc_correct() needs at least 2 distinct GC values", {
    bc <- dt(chr="1", start=1:3, end=2:4, count=c(0L, 10L, 20L), GC=c(0.4, 0.5, 0.6))
    r <- gc_correct(data.table::copy(bc))
    expect_equal(r$ratio, c(1, 11, 21) / 11)   # pseudocount 1, relative to the median
    # unguarded: lowess/approx errors
    expect_error(gc_correct(data.table::copy(bc[1])), "need at least two non-NA values to interpolate")
    expect_warning(expect_error(gc_correct(data.table::copy(bc)[, GC := 0.5]),
        "need at least two non-NA values to interpolate"), "collapsing to unique 'x' values")
    expect_error(gc_correct(data.table::copy(bc)[, GC := NA_real_]), "'delta' must be finite and > 0")
})

test_that("collapse_binned_counts() makes one partial bin for a short chromosome", {
    bc <- dt(chr="1", start=1:3, end=2:4, count=c(0L, 10L, 20L), GC=c(0.4, 0.5, 0.6))
    r <- scan2:::collapse_binned_counts(data.table::copy(bc), n.bins=10)
    expect_equal(nrow(r), 1L)
    expect_equal(r$count, 30L)
    expect_equal(c(r$start, r$end), c(1L, 4L))
    # bins do not cross chromosomes
    r <- scan2:::collapse_binned_counts(rbind(bc, data.table::copy(bc)[, chr := "2"]), n.bins=2)
    expect_equal(r$chr, c("1", "1", "2", "2"))
    expect_equal(r$count, c(10L, 20L, 10L, 20L))
})

test_that("find_nearest_germline() gives NA right of the last germline site", {
    som <- dt(chr=c("1", "1", "2", "3"), pos=c(50, 900, 40, 5))
    germ <- dt(chr=c("1", "1", "2"), pos=c(100, 200, 10))
    # left of the first site: the first site; right of the last site, a
    # chromosome with one site or none: NA (unguarded)
    expect_equal(find_nearest_germline(som, germ, chrs=c("1", "2", "3"))$nearest.het, c(100, NA, NA, NA))
})

test_that("adjust_phase() swaps alleles and needs 2 complete sites", {
    p <- dt(pos=c(1L, 10L, 20L), phased.hap1=c(9L, 1L, 9L), phased.hap2=c(1L, 9L, 1L))
    utils::capture.output(adjust_phase(p, quiet=TRUE))
    expect_equal(p$phase.adjusted, c(FALSE, TRUE, FALSE))
    expect_equal(p$phased.hap1, c(9L, 9L, 9L))
    # unguarded: cor() of fewer than 2 complete pairs
    expect_error(utils::capture.output(adjust_phase(dt(pos=1L, phased.hap1=1L, phased.hap2=1L), quiet=TRUE)),
        "no complete element pairs")
})

test_that("tiling for parallelization: at least one tile per chromosome", {
    tiles <- function(gr, total.tiles=5)
        length(scan2:::analysis_set_tiling_for_parallelization_helper(gr, total.tiles=total.tiles,
            min.tile.width=1e5, n.cores=1, quiet=TRUE))
    expect_equal(tiles(GenomicRanges::GRanges("1", IRanges::IRanges(1, 1e6))), 5L)
    # narrower than min.tile.width: one tile
    expect_equal(tiles(GenomicRanges::GRanges("1", IRanges::IRanges(1, 1000))), 1L)
    # fewer tiles than chromosomes: raised to one per chromosome
    expect_equal(tiles(GenomicRanges::GRanges(c("1", "2", "3"), IRanges::IRanges(1, 1e6)), total.tiles=1), 3L)
})
