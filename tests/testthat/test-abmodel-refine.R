# abmodel_refine_parameter_space() draws each chunk's parameter sets from the
# stream future_lapply(future.seed=0) gave the chunk and computes all the
# likelihoods on C threads. It must equal the future_lapply() version,
# abmodel_refine_parameter_space_r(), exactly, and leave the caller's random
# number generator in the same state, with any number of threads.

test_that("with_future_seed_streams() reproduces future_lapply(future.seed=0)", {
    old.plan <- future::plan(future::sequential)
    on.exit(future::plan(old.plan), add=TRUE)
    f <- function(i) c(i, runif(2), rnorm(1))
    for (kind in c("Mersenne-Twister", "L'Ecuyer-CMRG")) {
        withr::local_seed(7, .rng_kind=kind)
        a <- future.apply::future_lapply(1:4, f, future.seed=0)
        a.state <- .Random.seed
        withr::local_seed(7, .rng_kind=kind)
        b <- with_future_seed_streams(4, seed=0, f)
        expect_identical(b, a)
        expect_identical(.Random.seed, a.state)
    }
})

for (g in c('legacy', 'hg38')) {
    test_that(paste("threaded AB refinement equals the future_lapply() version,", g, "set"), {
        old.plan <- future::plan(future::sequential)
        on.exit(future::plan(old.plan), add=TRUE)
        f <- function(name) system.file('extdata', paste0(g, '_tiny_', name), package='scan2')
        config <- yaml::read_yaml(f('config.yaml'))
        si <- scan2:::genome_string_to_seqinfo_object(config$genome)
        chrom <- if (g == 'hg38') 'chr22' else '22'
        hsnps <- read_training_hsnps(f('integrated_table.tab.gz'), sample.id='h25',
            region=as(si, 'GRanges')[chrom,], quiet=TRUE)
        hsnps <- abmodel_downsample_hsnps(hsnps, hsnp.tilesize=20, n.tiles=4, seed=1, verbose=FALSE)
        args <- list(hsnps=hsnps, n.chunks=3, n.logp.samples.per.chunk=7, top.n=5, hsnp.tilesize=20)
        set.seed(4)
        capture.output(r <- do.call(abmodel_refine_parameter_space_r, args))
        r.state <- .Random.seed
        for (threads in c(1L, 3L)) {
            withr::local_options(scan2.threads=threads)
            set.seed(4)
            capture.output(n <- do.call(abmodel_refine_parameter_space, args))
            expect_identical(n, r)
            expect_identical(.Random.seed, r.state)
        }
        expect_identical(nrow(n$logp.samples), 21L)
    })
}
