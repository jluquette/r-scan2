# make_callable_regions() streams the depth matrix in compiled code. It must
# give exactly the per-tile R version's ranges, make_callable_regions_r(),
# including runs split at tile boundaries, at any number of threads.

test_that("compiled callable regions equal the per-tile R version", {
    x <- make_scan(config.path=system.file('extdata', 'legacy_tiny_config.yaml', package='scan2'),
        single.cell='h25')
    set.seed(4)
    n <- 3000
    # long runs of high depth (crossing tile boundaries), gaps, low depth and
    # missing positions
    dp <- function() { v <- rep(c(30L, 1L, 30L, 0L), times=c(1200, 40, 1500, 260)); v[sample(n, 200)] <- sample(0:40, 200, replace=TRUE); v }
    keep <- sort(sample(n, n - 50))
    m <- data.frame(chr=rep(c('22', 'X'), each=length(keep)), pos=rep(keep, 2),
        hunamp=c(dp()[keep], dp()[keep]), h25=c(dp()[keep], dp()[keep]), other=0L, stringsAsFactors=FALSE)
    d <- withr::local_tempdir()
    txt <- file.path(d, 'joint_depth_matrix.tab')
    writeLines(paste(c('#chr', 'pos', 'hunamp', 'h25', 'other'), collapse='\t'), txt)
    data.table::fwrite(m, txt, sep='\t', append=TRUE, col.names=FALSE)
    gz <- Rsamtools::bgzip(txt, paste0(txt, '.gz'))
    Rsamtools::indexTabix(gz, format='vcf')   # as the pipeline indexes it

    # tiles cutting through runs, one with no callable positions (22:1201-1240)
    tiles <- GenomicRanges::GRanges(c('22', '22', '22', '22', 'X', 'X'),
        IRanges::IRanges(c(1, 601, 1201, 1241, 1, 1501), c(600, 1200, 1240, 3000, 1500, 3000)),
        seqinfo=x@genome.seqinfo)

    old.plan <- future::plan(future::sequential)
    on.exit(future::plan(old.plan), add=TRUE)
    for (mt in c('snv', 'indel')) {
        # the R version's c() warns that chromosomes 22 and X share no seqlevels
        r <- suppressWarnings(scan2:::make_callable_regions_r(x, gz, muttype=mt,
            grs.for.parallelization=tiles, report.mem=FALSE))
        for (threads in c(1L, 3L)) {
            withr::local_options(scan2.threads=threads)
            c <- make_callable_regions(x, gz, muttype=mt, grs.for.parallelization=tiles, report.mem=FALSE)
            expect_identical(c, r)
        }
    }
    # a run crossing the 22:600/601 boundary is two ranges
    expect_true(all(c(600L, 601L) %in% c(GenomicRanges::end(c$regions), GenomicRanges::start(c$regions))))
    # no tiles with callable positions: an empty GRanges, as before
    empty <- tiles[3]
    expect_identical(make_callable_regions(x, gz, grs.for.parallelization=empty, report.mem=FALSE),
        scan2:::make_callable_regions_r(x, gz, grs.for.parallelization=empty, report.mem=FALSE))
})
