# Minimal-input unit tests: mutation burden estimators and somatic
# sensitivity (sensitivity.R, mutburden.R). They pin CURRENT behavior on
# degenerate inputs; see test-unit-fdr.R. The estimators return 0 (mean:
# NaN) when no bin is informative; Phase 12 changes them to NA (plan doc).

dt <- data.table::data.table
# sensitivity bins: none informative (sens 0 or no germline sites), all with
# zero calls, and a normal pair
st.none <- dt(sens=c(0, 0.5), ntotal=c(5, 0), ncalls=c(1L, 2L), n=c(10, 10), pred=c(0.1, 0.2))
st.zero <- dt(sens=c(0.5, 0.8), ntotal=c(5, 5), ncalls=c(0L, 0L), n=c(10, 10), pred=c(0.5, 0.8))
st.ok <- dt(sens=c(0.5, 0.8), ntotal=c(5, 5), ncalls=c(2L, 3L), n=c(10, 10), pred=c(0.5, 0.8))

test_that("poisson_estimator() with no informative bins or no calls", {
    r <- poisson_estimator(st.none)
    expect_null(r$model)
    expect_equal(r$burden, 0)
    # all calls 0: the glm still fits and gives a burden of about 0
    b <- suppressWarnings(poisson_estimator(st.zero)$burden)
    expect_true(b > 0 && b < 1e-6)
    expect_gt(poisson_estimator(st.ok)$burden, 1)
})

test_that("negbin_estimator() returns a NULL model and burden 0 when it cannot fit", {
    for (s in list(st.none, st.zero)) {
        r <- negbin_estimator(s)
        expect_null(r$model)
        expect_equal(r$burden, 0)
    }
    # two bins are too few for glm.nb: its error is caught and printed
    expect_output(r <- suppressWarnings(negbin_estimator(st.ok)), "ERROR occurred in MASS::glm.nb")
    expect_null(r$model)
    expect_equal(r$burden, 0)
})

test_that("mean_estimator() gives NaN with no informative bins (others give 0)", {
    expect_true(is.nan(mean_estimator(st.none)$burden))
    expect_equal(mean_estimator(st.zero)$burden, 0)
    expect_equal(mean_estimator(st.ok)$burden, 7.75)
})

test_that("sim_negbin_estimator() gives 0 with no informative bins or no calls", {
    expect_equal(sim_negbin_estimator(st.none, n.sims=5)$burden, 0)
    expect_equal(sim_negbin_estimator(st.zero, n.sims=5)$burden, 0)
})

test_that("somatic_sensitivity() refuses both object and data", {
    expect_error(somatic_sensitivity(object=1, data=dt()), "exactly one of `object` or `data` may be specified")
})

# compute_mutburden_helper(): germline training sites, somatic sites, static
# filter parameters, a (single cell x bulk) depth table
germ <- function(dp) dt(dp=dp, bulk.dp=20L, training.pass=rep(c(TRUE, FALSE), length.out=length(dp)))
som <- function() dt(dp=c(5L, 15L, 25L), pass=c(TRUE, TRUE, FALSE))
sfp <- list(min.bulk.dp=11, max.bulk.alt=0, max.bulk.af=1, max.bulk.binom.prob=1)
dptab <- matrix(1, nrow=101, ncol=101)
helper <- function(g, s=som(), p=sfp) scan2:::compute_mutburden_helper(g, s, p, dptab, copy.number=2, dna.content.gbp=3)

test_that("compute_mutburden_helper() needs at least 100 germline sites", {
    expect_warning(r <- helper(germ(rep(10L, 50))), "only 50 resampled germline sites were detected")
    expect_equal(nrow(r), 3L)
    expect_true(all(is.na(r$burden)))
    expect_equal(unique(r$reason), "insufficient germline sites (50)")
})

test_that("compute_mutburden_helper() needs 4 distinct depth quartiles", {
    expect_warning(r <- helper(germ(c(rep(0L, 150), 1:50))), "could not derive unique breakpoints")
    expect_true(all(is.na(r$burden)))
    expect_match(unique(r$reason), "^could not create 4 depth quantiles")
})

test_that("compute_mutburden_helper() rows are Q1, middle 50% and Q4", {
    r <- helper(germ(rep(1:40, 5)))
    expect_equal(r$ncalls, c(1L, 1L, 0L))
    expect_equal(r$callable.bp, c(900, 1800, 900))   # Q3 merged into Q2
    expect_equal(r$burden[3], 0)
    # sum(ncalls) / burden: Inf in the quartile with no calls (unguarded)
    expect_equal(r$somatic.sens[3], Inf)
    expect_equal(unique(r$reason), "")
})

test_that("compute_mutburden_helper() with no somatic calls: burden 0, NaN sensitivity", {
    r <- helper(germ(rep(1:40, 5)), s=dt(dp=integer(0), pass=logical(0)))
    expect_equal(r$burden, c(0, 0, 0))
    expect_true(all(is.nan(r$somatic.sens)))
})

test_that("compute_mutburden_helper() flags unsupported bulk filters", {
    expect_warning(r <- helper(germ(rep(1:40, 5)), p=modifyList(sfp, list(max.bulk.alt=1))),
        "mutation burdens must be extrapolated on autosomes and without clonal mutations")
    expect_true(all(r$unsupported.filters))
    expect_match(unique(r$reason), "^unsupported bulk filters")
})
