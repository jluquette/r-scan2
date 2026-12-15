# Minimal-input unit tests: summary compression (summary.R), accessor
# helpers (accessors.R), shared calls (shared.R), mutation signatures and
# rescue (plotting.R, mutsig_rescue.R) and AB estimates (compute.R). They
# pin CURRENT behavior on degenerate inputs; see test-unit-fdr.R.

dt <- data.table::data.table

test_that("quantize_raw1() maps the range to 0..254 and NA to 255", {
    q <- scan2:::quantize_raw1(c(0, 0.5, 1, NA))
    expect_equal(as.integer(q), c(0L, 127L, 254L, 255L))
    expect_equal(scan2:::unquantize_raw1(q), c(0, 127/254, 1, NA))
})

test_that("quantize_raw1/2() on constant, empty and all-NA vectors", {
    # constant: 0/0 is NA, coerced to raw 00 with a warning; round trip still exact
    expect_warning(q <- scan2:::quantize_raw1(c(2, 2, 2)), "out-of-range values treated as 0")
    expect_equal(as.integer(q), c(0L, 0L, 0L))
    expect_equal(scan2:::unquantize_raw1(q), c(2, 2, 2))
    expect_warning(q <- scan2:::quantize_raw2(c(3, 3)), "out-of-range values treated as 0")
    expect_equal(scan2:::unquantize_raw2(q), c(3, 3))
    # empty or all NA: min/max warn (range Inf..-Inf); NA stays NA
    expect_warning(expect_warning(q <- scan2:::quantize_raw1(numeric(0)), "no non-missing arguments to min"),
        "no non-missing arguments to max")
    expect_length(q, 0)
    expect_warning(expect_warning(q <- scan2:::quantize_raw1(c(NA_real_, NA)), "min"), "max")
    expect_equal(as.integer(q), c(255L, 255L))
    expect_true(all(is.na(scan2:::unquantize_raw1(q))))
    # raw2 stores 2 bytes per value
    expect_length(scan2:::quantize_raw2(c(0, 0.5, 1, NA)), 8)
})

test_that("approxify_to_density() needs at least 2 values", {
    # unguarded: density() errors
    expect_warning(expect_error(scan2:::approxify_to_density(table(numeric(0)), from=0, to=1),
        "need at least 2 points to select a bandwidth automatically"), "sum\\(weights\\) != 1")
    expect_error(scan2:::approxify_to_density(table(0.5), from=0, to=1),
        "need at least 2 points to select a bandwidth automatically")
})

test_that("is_qs_legacy() recognizes the qs header only", {
    expect_false(scan2:::is_qs_legacy(raw(0)))
    expect_true(scan2:::is_qs_legacy(as.raw(c(0x0b, 0x0e, 0x0a, 0x0c, 1))))
    expect_false(scan2:::is_qs_legacy(as.raw(1:5)))
})

test_that("check_scan2_list() refuses empty and mixed lists", {
    msg <- "x must be a non-empty list of SCAN2 or summary.SCAN2 objects"
    expect_error(scan2:::check_scan2_list(list()), msg)
    expect_error(scan2:::check_scan2_list(list(1)), msg)
})

test_that("helper_ab_fits(type='mean') errors with one autosome", {
    ap <- matrix(c(1, 2, 3, 4, 5, 6, 7, 8), 2, 4, byrow=TRUE, dimnames=list(c("1", "X"), c("a", "b", "c", "d")))
    expect_equal(unlist(helper_ab_fits(ap, "c1", type="mean")), c(a=3, b=4, c=5, d=6))
    # unguarded: dropping X leaves one row, which drops to a vector
    expect_error(helper_ab_fits(ap, "c1", type="mean", sex.chroms="X"), "'x' must be an array of at least two dimensions")
})

test_that("helper_dp_distn() errors on an empty depth distribution", {
    expect_equal(unname(helper_dp_distn(c(5, 3), "c1")), cbind(0:1, c(5, 3)))
    # unguarded: 0:-1
    expect_error(helper_dp_distn(numeric(0), "c1"), "length of 'dimnames'")
})

test_that("shared_classifier() classes and its index requirement", {
    idx <- function(d) { data.table::setindex(d, chr, pos, refnt, altnt); d }
    d1 <- idx(dt(chr="1", pos=1:4, refnt="A", altnt="C", pass=c(TRUE, TRUE, TRUE, FALSE),
        scalt=c(3L, 0L, 1L, 5L), dp=c(10L, 10L, 3L, 10L)))
    d2 <- idx(dt(chr="1", pos=c(1:3, 5L), refnt="A", altnt="C", pass=c(FALSE, FALSE, FALSE, TRUE),
        scalt=c(4L, NA, 2L, 3L), dp=c(10L, NA, 10L, 3L)))
    r <- shared_classifier(d1, d2)
    # 1: alt reads >= 3 in both; 2: 0 alt and NA depth in the other (NA
    # counts as 0 alt reads and enough depth); 3: 1 and 2 alt reads; 4: no
    # pass; 5: depth 3 is too low for private
    expect_equal(r$classification, c("shared", "private", "indeterminate", "none", "indeterminate"))
    expect_error(shared_classifier(dt(chr="1"), d2), "d1 must be index\\(\\)ed")
})

test_that("as_spectrum() keeps zero channels and does not normalize no mutations", {
    s <- as_spectrum(factor(character(0), levels=c("a", "b")), eps=0.1)
    expect_equal(as.integer(s), c(0L, 0L))   # no eps, no division by 0
    s <- as_spectrum(factor(c("a", "a"), levels=c("a", "b")), eps=0.1)
    expect_equal(as.numeric(s), c(2.1, 0.1) / 2.2)
})

test_that("get_sig_score() with no mutations or a zero signature channel", {
    sig <- c(0.5, 0.3, 0.2)
    art <- c(0.1, 0.1, 0.8)
    r <- get_sig_score(factor(character(0), levels=c("a", "b", "c")), sig, art)
    # both weights are 0 + eps; relative error 0/0
    expect_equal(c(r$weight.true, r$weight.artifact), c(0.001, 0.001))
    expect_true(is.nan(r$rel.error))
    expect_equal(r$postp, log10(art) - log10(sig))
    # true signature 0 in a channel: postp Inf there (unguarded)
    r <- get_sig_score(factor(c("a", "b"), levels=c("a", "b", "c")), c(0.5, 0.5, 0), art)
    expect_equal(r$postp[3], Inf)
})

test_that("sig_homogeneity_test_vs_sig() is 0 with no mutations", {
    t0 <- table(factor(character(0), levels=c("a", "b", "c")))
    expect_equal(sig_homogeneity_test_vs_sig(t0, c(0.5, 0.3, 0.2), n.samples=10), 0)
})

test_that("compute_ab_given_sites_and_training_data() with no sites", {
    fits <- matrix(1, 1, 4, dimnames=list("1", c("a", "b", "c", "d")))
    r <- scan2:::compute_ab_given_sites_and_training_data(dt(chr=character(0), pos=integer(0)),
        dt(chr="1", pos=1L), fits, quiet=TRUE)
    expect_equal(nrow(r), 0L)
    expect_equal(colnames(r), c("gp.mu", "gp.sd"))
})
