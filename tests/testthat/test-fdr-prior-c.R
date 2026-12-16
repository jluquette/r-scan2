# The FDR prior's simulations in C (estimate_somatic_burden(),
# src/fdr_prior.c) must draw what the R version (estimate_somatic_burden_r())
# draws: same results, same random number generator state afterwards.

compare_burden <- function(fc, kind, seed, ...) {
    set.seed(seed, kind=kind)
    a <- scan2:::estimate_somatic_burden_r(fc, ...)
    ra <- .Random.seed
    set.seed(seed, kind=kind)
    b <- scan2:::estimate_somatic_burden(fc, ...)
    rb <- .Random.seed
    list(a=a, b=b, ra=ra, rb=rb)
}

test_that("estimate_somatic_burden() matches the R version", {
    for (kind in c("Mersenne-Twister", "L'Ecuyer-CMRG")) {
        for (trial in 1:12) {
            set.seed(trial, kind=kind)
            K <- c(3, 7, 20)[trial %% 3 + 1]
            g <- as.integer(rpois(K, c(0.5, 5, 200)[trial %% 3 + 1]))
            if (all(g == 0)) g[1] <- 1L
            s <- as.integer(rpois(K, c(1, 10, 100)[(trial %/% 3) %% 3 + 1]))
            if (sum(s) < 2) s[1] <- 5L
            r <- compare_burden(list(g=g, s=s), kind, trial + 1000,
                max.s=sum(s), n.subpops=min(sum(s), 100))
            expect_identical(r$b, r$a)
            expect_identical(r$rb, r$ra)
        }
    }
})

test_that("estimate_somatic_burden() matches at default sizes and with no overlap", {
    g <- c(1, 5, 20, 40, 20, 5, 1) * 10
    s <- c(30, 20, 10, 8, 4, 1, 0)
    r <- compare_burden(list(g=g, s=s), "Mersenne-Twister", 1)
    expect_identical(r$b, r$a)
    expect_identical(r$rb, r$ra)
    # germline and somatic VAFs in different bins: nothing fits
    r <- compare_burden(list(g=c(0, 0, 10), s=c(5, 0, 0)), "Mersenne-Twister", 2, max.s=5)
    expect_identical(r$b, r$a)
    expect_identical(unname(r$b), c(0, 0))
})

test_that("the C simulations reject bad weights", {
    expect_error(.Call(scan2:::C_fdr_prior_fraction_embedded, c(0, 0), c(1, 1), 1L, 10L), "no positive weight")
    expect_error(.Call(scan2:::C_fdr_prior_fraction_embedded, c(1, -1), c(1, 1), 1L, 10L), "bad weight")
    expect_error(.Call(scan2:::C_fdr_prior_fraction_embedded, c(1, 1), c(1, 1, 1), 1L, 10L), "differ in length")
})
