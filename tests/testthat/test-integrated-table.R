# make_integrated_table() annotates all tiles at once. It must give exactly
# the table, resampling details and random number state of the per-tile
# version, make_integrated_table_r(), also when the tiles span several
# chromosomes whose name order (10 < 2 < 22 < X) differs from genome order.

# Copies the tiny set's chr22 rows to chromosomes 2, 10, 22 and X.
multichrom_copy <- function(path, prefix, dir) {
    lines <- readLines(path)
    header <- lines[startsWith(lines, '#')]
    data <- lines[!startsWith(lines, '#')]
    rest <- sub('^[^\t]*', '', data)
    out <- file.path(dir, sub('\\.gz$', '', basename(path)))
    writeLines(c(header, unlist(lapply(paste0(prefix, c('2', '10', '22', 'X')), paste0, rest))), out)
    gz <- Rsamtools::bgzip(out, paste0(out, '.gz'), overwrite=TRUE)
    Rsamtools::indexTabix(gz, seq=1, start=2, end=2, skip=length(header), comment='#')
    gz
}

for (g in c('legacy', 'hg38')) {
    test_that(paste("one-pass integrated table equals the per-tile version,", g, "set, 4 chromosomes"), {
        prefix <- if (g == 'hg38') 'chr' else ''
        d <- withr::local_tempdir()
        f <- function(name) system.file('extdata', paste0(g, '_tiny_', name), package='scan2')
        mmq60 <- multichrom_copy(f('mmq60.tab.gz'), prefix, d)
        mmq1 <- multichrom_copy(f('mmq1.tab.gz'), prefix, d)
        phase <- multichrom_copy(f('phase_info.tab.gz'), prefix, d)
        panel <- multichrom_copy(f('cross_sample_panel.tab.gz'), prefix, d)
        pos <- as.integer(sub('^[^\t]*\t([0-9]+).*', '\\1',
            grep('^#', readLines(f('mmq60.tab.gz')), value=TRUE, invert=TRUE)))

        for (legacy in c(TRUE, FALSE)) for (sex in c('female', 'male')) {
            config <- yaml::read_yaml(f('config.yaml'))
            config$mimic_legacy <- legacy
            config$sex <- sex
            cy <- file.path(d, 'config.yaml')
            yaml::write_yaml(config, cy)
            dummy <- make_scan(config.path=cy)
            # 3 tiles per chromosome, in genome order, cutting through the sites
            cuts <- as.integer(stats::quantile(pos, c(1/3, 2/3)))
            chroms <- paste0(prefix, c('2', '10', '22', 'X'))
            ends <- GenomeInfoDb::seqlengths(dummy@genome.seqinfo)[chroms]
            tiles <- GenomicRanges::GRanges(rep(chroms, each=3),
                IRanges::IRanges(rep(c(1, cuts + 1), 4), as.vector(rbind(cuts[1], cuts[2], ends))),
                seqinfo=dummy@genome.seqinfo)

            old.plan <- future::plan(future::sequential)
            set.seed(5)
            r <- scan2:::make_integrated_table_r(dummy, mmq60, mmq1, phase, panel=panel,
                grs.for.parallelization=tiles)
            r.rng <- .Random.seed
            future::plan(old.plan)
            set.seed(5)
            n <- make_integrated_table(dummy, mmq60, mmq1, phase, panel=panel,
                grs.for.parallelization=tiles)
            expect_identical(.Random.seed, r.rng)
            expect_identical(n, r)
            expect_identical(unique(n$gatk$chr), chroms)
        }
    })
}
