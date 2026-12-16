# cigar_emp_score() counts null sites by sorting, in compiled code. It must
# give exactly what R's mean(xt >= x & yt >= y, na.rm=TRUE) gives for every
# site, NA, NaN, Inf and ties included.

test_that("compiled CIGAR scores equal the R calculation", {
    set.seed(7)
    gen <- function(k) {
        v <- sample(c(0, 0.1, 0.25, 1/3, 0.5, 1, Inf, NaN, NA), k, replace=TRUE)
        if (k > 1) v[seq(1, k, 2)] <- runif(length(seq(1, k, 2)))
        v
    }
    for (it in 1:60) {
        m <- sample(c(0, 1, 3, 40, 200), 1)
        n <- sample(c(0, 1, 4, 150), 1)
        null <- data.frame(hs.score.x=gen(m), hs.score.y=gen(m))
        test <- data.frame(hs.score.x=gen(n), hs.score.y=gen(n),
            dp.cigars=sample(c(0, 4, NA), n, replace=TRUE),
            dp.cigars.bulk=sample(c(0, 7, NA), n, replace=TRUE))
        for (legacy in c(TRUE, FALSE)) {
            r <- as.double(scan2:::cigar_emp_score_r(null, test, 'hs', legacy=legacy, quiet=TRUE))
            c <- cigar_emp_score(null, test, 'hs', legacy=legacy, quiet=TRUE)
            expect_identical(c, r)
            expect_identical(is.nan(c), is.nan(r))   # NaN, not NA, where R gives NaN
        }
    }
})
