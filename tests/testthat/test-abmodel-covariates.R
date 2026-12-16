# compute_spatial_sensitivity_abmodel() reads each chromosome's training
# hSNPs once and gives each tile's windows the slice its own read gave. It
# must equal the per-tile version, compute_spatial_sensitivity_abmodel_r(),
# exactly: windows spanning tile boundaries, tiles far from any hSNP (wider
# flanks) and any number of threads.

for (g in c('legacy', 'hg38')) {
    test_that(paste("one-pass AB covariates equal the per-tile version,", g, "set"), {
        f <- function(name) system.file('extdata', paste0(g, '_tiny_', name), package='scan2')
        fits <- get(load(f('fits.rda')))
        config <- yaml::read_yaml(f('config.yaml'))
        si <- scan2:::genome_string_to_seqinfo_object(config$genome)
        chrom <- if (g == 'hg38') 'chr22' else '22'
        # 10 kb windows over the hSNPs and past them (29.5-32.5 Mb), and a
        # stretch 8 Mb away from any hSNP (40-40.5 Mb)
        starts <- c(seq(29.5e6, 32.49e6, by=1e4), seq(40e6, 40.49e6, by=1e4)) + 1
        windows <- GenomicRanges::GRanges(chrom, IRanges::IRanges(starts, width=1e4), seqinfo=si)
        # tiles cutting through windows, plus one around the far stretch
        tiles <- GenomicRanges::GRanges(chrom,
            IRanges::IRanges(c(29.5e6 + 1, 30.3e6 + 5001, 31.1e6 + 777, 39e6), c(30.3e6 + 5000, 31.1e6 + 776, 32.5e6, 41e6)),
            seqinfo=si)
        old.plan <- future::plan(future::sequential)
        on.exit(future::plan(old.plan), add=TRUE)
        # the per-tile version's trim() warns at the chromosome's end
        r <- suppressWarnings(scan2:::compute_spatial_sensitivity_abmodel_r(single.cell.id='h25',
            ab.fits=fits, integrated.table.path=f('integrated_table.tab.gz'), grs.for.sens=windows,
            grs.for.parallelization=tiles, report.mem=FALSE))
        for (threads in c(1L, 3L)) {
            withr::local_options(scan2.threads=threads)
            n <- compute_spatial_sensitivity_abmodel(single.cell.id='h25', ab.fits=fits,
                integrated.table.path=f('integrated_table.tab.gz'), grs.for.sens=windows,
                grs.for.parallelization=tiles, report.mem=FALSE)
            expect_identical(n, r)
        }
        expect_identical(nrow(n), length(windows))
    })
}
