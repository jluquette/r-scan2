# Minimal-input unit tests: mutation models, FDR priors and FDRs (compute.R).
#
# These pin the CURRENT behavior on degenerate inputs (no data, one site,
# zero denominators, out-of-range values), including behavior that looks
# wrong; such cases say so in a comment and are on the bug list or flagged
# for it. A change to any of them must be intended. They check which branch
# is taken rather than exact floating-point values, so they hold on every
# platform. More are added in Phase 11 for each function before it is
# optimized.

dt <- data.table::data.table

test_that("bin_afs() counts af=0 in the first bin and af=1 in the last", {
    b <- scan2:::bin_afs(c(0, 0.025, 0.5, 1), bins=20)
    expect_length(b, 20)
    expect_equal(unname(b[1]), 2L)    # 0 and 0.025
    expect_equal(unname(b[10]), 1L)   # 0.5 is in (0.45, 0.5]
    expect_equal(unname(b[20]), 1L)
    expect_equal(sum(scan2:::bin_afs(numeric(0))), 0L)
})

test_that("compute_nearest() gives Inf for a mutation alone in its sample", {
    expect_equal(scan2:::compute_nearest(dt(sample="a", chr="1", pos=100L))$nearest, Inf)
    expect_equal(scan2:::compute_nearest(dt(sample="a", chr="1", pos=c(100L, 150L)))$nearest, c(50, 50))
})

test_that("fcontrol() returns a zero burden and no populations without germline AFs", {
    for (germ in list(data.frame(af=c(0, 0, NA)), data.frame(af=numeric(0)))) {
        fc <- scan2:::fcontrol(germ, data.frame(af=c(0.2, 0.3)), quiet=TRUE)
        expect_equal(unname(fc$est.somatic.burden), c(0, 0))
        expect_null(fc$pops)
        expect_equal(sum(fc$g), 0L)
    }
})

test_that("mut_model_tables() at depth 0 is one row of probability 1", {
    t0 <- scan2:::mut_model_tables(dp=0, gp.mu=0, gp.sd=1)
    expect_equal(nrow(t0), 1L)
    expect_equal(unlist(t0[1, c("mut", "pre", "mda")], use.names=FALSE), c(1, 1, 1))
    expect_equal(scan2:::mut_model_tables(dp=2, gp.mu=0, gp.sd=1)$dps, 0:2)
})

test_that("compute_pvs_and_betas() on degenerate sites", {
    # depth 0: every p-value and beta is 1
    r <- scan2:::compute_pvs_and_betas(0L, 0L, 0, 1, verbose=FALSE)
    expect_equal(unlist(r, use.names=FALSE), rep(1, 5))
    # more alt reads than depth: all NA (unguarded; cannot occur in GATK data)
    r <- scan2:::compute_pvs_and_betas(5L, 3L, 0, 1, verbose=FALSE)
    expect_true(all(is.na(unlist(r))))
    # no sites: errors (unguarded; compute_models() skips the call when empty)
    expect_error(scan2:::compute_pvs_and_betas(integer(0), integer(0), numeric(0), numeric(0), verbose=FALSE),
        "rownames")
})

test_that("compute_fdr_legacy() returns empty vectors for no sites", {
    r <- scan2:::compute_fdr_legacy(integer(0), integer(0), numeric(0), numeric(0), numeric(0), numeric(0), verbose=FALSE)
    expect_identical(r, list(lysis.fdr=numeric(0), mda.fdr=numeric(0)))
})

test_that("min_fdr() with zero denominators or a p-value above 1", {
    # alpha*na + beta*nt == 0 gives fdr 0 for those rows, but the prepended
    # (alpha=1, beta=0, fdr=1) row is the only one with alpha >= pv: 1
    expect_equal(scan2:::min_fdr(pv=0.5, alphas=c(0, 0.1), betas=c(0, 0.2), nt=0, na=0), 1)
    expect_equal(scan2:::min_fdr(pv=0, alphas=c(0.1, 0.5), betas=c(0.2, 0.6), nt=1, na=1), 1/3)
    # pv > 1 (float drift): no row qualifies, min() warns and NA is returned (unguarded)
    expect_warning(r <- scan2:::min_fdr(pv=1.0000001, alphas=c(0.1, 0.5), betas=c(0.2, 0.6), nt=1, na=1),
        "no non-missing arguments to min")
    expect_true(is.na(r))
})

test_that("compute_fdr_prior_data_for_candidates() with no hSNPs", {
    h0 <- dt(af=numeric(0), dp=integer(0))
    expect_error(scan2:::compute_fdr_prior_data_for_candidates(dt(af=c(0.1, 0.2), dp=c(10L, 12L)), h0, quiet=TRUE),
        "0 hsnps provided but 2 candidate sites provided")
    pd <- scan2:::compute_fdr_prior_data_for_candidates(h0, h0, quiet=TRUE)
    # max.dp 0: two depth columns (0 and >0), every table entry is eps
    expect_equal(pd$max.dp, 0)
    expect_equal(dim(pd$nt.tab), c(20L, 2L))
    expect_true(all(pd$nt.tab == pd$eps) && all(pd$na.tab == pd$eps))
    expect_equal(pd$candidates.used, 0L)
    expect_equal(scan2:::make_nt_tab(pd), pd$nt.tab)
    expect_equal(scan2:::make_na_tab(pd), pd$na.tab)
})

test_that("estimate_fdr_priors() puts af=0 in the first VAF bin and caps depth", {
    hs <- dt(af=c(0.4, 0.5, 0.6), dp=c(10L, 20L, 30L))
    pd <- scan2:::compute_fdr_prior_data_for_candidates(dt(af=c(0.1, 0.3), dp=c(10L, 40L)), hs, quiet=TRUE)
    pr <- scan2:::estimate_fdr_priors(dp=c(0L, 10L, 1000L), af=c(0, 0, 0.3), prior.data=pd)
    expect_equal(pr$nt, rep(pd$eps, 3))
    # depth 1000 > max.dp: the overflow column (max.dp + 2), where the depth-40
    # candidate was counted; af 0.3 is VAF bin ceiling(0.3 * 20) = 6
    expect_equal(ncol(pd$na.tab), pd$max.dp + 2)
    expect_equal(pr$na[3], pd$na.tab[6, pd$max.dp + 2])
    expect_equal(pr$na[3], 0.9)
    # no data at all: eps everywhere
    h0 <- dt(af=numeric(0), dp=integer(0))
    pd0 <- scan2:::compute_fdr_prior_data_for_candidates(h0, h0, quiet=TRUE)
    expect_equal(scan2:::estimate_fdr_priors(dp=c(0L, 5L), af=c(0, 0.5), prior.data=pd0),
        list(nt=c(0.1, 0.1), na=c(0.1, 0.1)))
})

test_that("resample_germline() with no sites returns an empty selection", {
    r <- suppressWarnings(scan2:::resample_germline(dt(chr=character(0), pos=integer(0)), dt(chr="1", pos=10L)))
    expect_equal(nrow(r$selection), 0L)
    expect_null(r$dist.s)
    expect_null(r$dist.h)
})

test_that("get_distance_distn() errors when no distance is in range", {
    # unguarded: hist() of an empty vector warns about min/max, then errors
    expect_warning(expect_warning(expect_error(scan2:::get_distance_distn(c(0.5, 6))),
        "no non-missing arguments to min"), "no non-missing arguments to max")
    h <- scan2:::get_distance_distn(c(1.5, 2, 2.5, 3))
    expect_equal(sum(h$density), 1)
})
