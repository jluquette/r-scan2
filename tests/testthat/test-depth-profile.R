# digest_depth_profile() counts the joint depth table in one compiled pass.
# It must give exactly the R version's tables (one digest_depth_2sample() per
# tile, summed), including how tabix returns records for each tile.

test_that("compiled depth profile equals the per-tile R version", {
    x <- make_scan(config.path=system.file('extdata', 'legacy_tiny_config.yaml', package='scan2'),
        single.cell='h25')
    set.seed(3)
    n <- 3000
    dp <- function() sample(c(0:12, 25, 600), n, replace=TRUE)   # 2+ digits, and above clamp
    m <- data.frame(chr=rep(c('22', 'X'), each=n), pos=rep(1:n, 2),
        h25=c(dp(), dp()), hunamp=c(dp(), dp()), other=c(dp(), dp()), stringsAsFactors=FALSE)
    # the pipeline's matrix has the bulk in column 3 and indexes with -p vcf -S 1
    m <- m[, c('chr', 'pos', 'hunamp', 'h25', 'other')]
    d <- withr::local_tempdir()
    txt <- file.path(d, 'joint_depth_matrix.tab')
    writeLines(paste(c('#chr', 'pos', 'hunamp', 'h25', 'other'), collapse='\t'), txt)
    data.table::fwrite(m, txt, sep='\t', append=TRUE, col.names=FALSE)
    gz <- Rsamtools::bgzip(txt, paste0(txt, '.gz'))
    Rsamtools::indexTabix(gz, format='vcf')

    tiles <- GenomicRanges::GRanges(c('22', '22', '22', 'X'),
        IRanges::IRanges(c(1, 1001, 2101, 1), c(1000, 2100, 3000, 3000)), seqinfo=x@genome.seqinfo)

    old.plan <- future::plan(future::sequential)
    on.exit(future::plan(old.plan), add=TRUE)
    for (clamp in c(10, 500)) {
        r <- scan2:::digest_depth_profile_r(x, gz, clamp.dp=clamp, grs.for.parallelization=tiles, report.mem=FALSE)
        c <- digest_depth_profile(x, gz, clamp.dp=clamp, grs.for.parallelization=tiles, report.mem=FALSE)
        expect_identical(c, r)
    }
    expect_gt(sum(c$dptab), 3000)   # the VCF-preset index returns some records twice (Bug list)
})
