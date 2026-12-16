# compute_ab_estimates(tiles=) estimates an object covering many tiles with
# one read of each chromosome's training hSNPs. It must give exactly what
# separate chunked objects give, one per tile (the chunk-edge effect included).

ab_per_tile_and_by_tile <- function(prefix, genome.tiles=8) {
    ext <- function(f) system.file('extdata', paste0(prefix, f), package='scan2')
    config <- ext('_config.yaml')
    inttab <- ext('_production_integrated_table.tab.gz')
    fits <- ext('_fits.rda')
    o <- make_scan(config.path=config, single.cell='h25')
    tiles <- analysis_set_tiling_for_parallelization(o, total.tiles=genome.tiles, n.cores=1, quiet=TRUE)

    per.tile <- data.table::rbindlist(lapply(seq_along(tiles), function(i) {
        x <- make_scan(config.path=config, single.cell='h25', region=tiles[i])
        x <- read_integrated_table(x, path=inttab, quiet=TRUE)
        x <- add_ab_fits(x, path=fits)
        x <- compute_ab_estimates(x, quiet=TRUE)
        x@gatk[, .(chr, pos, refnt, altnt, gp.mu, gp.sd, ab)]
    }))

    span <- GenomicRanges::GRanges(as.character(GenomicRanges::seqnames(tiles)[1]),
        IRanges::IRanges(min(GenomicRanges::start(tiles)), max(GenomicRanges::end(tiles))),
        seqinfo=GenomeInfoDb::seqinfo(tiles))
    y <- make_scan(config.path=config, single.cell='h25', region=span)
    y <- read_integrated_table(y, path=inttab, quiet=TRUE)
    keep <- IRanges::overlapsAny(GenomicRanges::GRanges(y@gatk$chr, IRanges::IRanges(y@gatk$pos, width=1)), tiles)
    y@gatk <- y@gatk[keep]
    y <- add_ab_fits(y, path=fits)
    y <- compute_ab_estimates(y, quiet=TRUE, tiles=tiles)
    list(per.tile=per.tile, by.tile=y@gatk[, .(chr, pos, refnt, altnt, gp.mu, gp.sd, ab)], tiles=tiles)
}

test_that("AB estimates by tile equal separate chunked objects (hs37d5 and hg38)", {
    for (prefix in c('legacy_tiny', 'hg38_tiny')) {
        r <- ab_per_tile_and_by_tile(prefix)
        expect_gt(length(r$tiles), 1)
        expect_gt(nrow(r$by.tile), 0)
        expect_identical(as.list(r$by.tile), as.list(r$per.tile), label=prefix)   # values; keys differ
    }
})

test_that("AB estimates by tile stop when a site is in no tile", {
    x <- make_scan(config.path=system.file('extdata', 'legacy_tiny_config.yaml', package='scan2'),
        single.cell='h25')
    tiles <- analysis_set_tiling_for_parallelization(x, total.tiles=2, n.cores=1, quiet=TRUE)
    sites <- data.table::data.table(chr='22', pos=1)
    expect_error(scan2:::compute_ab_estimates_by_tile(sites, tiles,
        integrated.table.path=system.file('extdata', 'legacy_tiny_production_integrated_table.tab.gz', package='scan2'),
        single.cell.id='h25', ab.fits=NULL, quiet=TRUE), '1 sites are not in any tile')
})

test_that("compute_ab_given_sites_and_training_data lines up sites on several chromosomes", {
    x <- example_scan2()
    hsnps <- get_training_sites_for_abmodel(x, region=NULL)
    sites <- x@gatk[somatic.candidate == TRUE][1:6, .(chr, pos)]
    one <- compute_ab_given_sites_and_training_data(sites, training.hsnps=hsnps, ab.fits=x@ab.fits, quiet=TRUE)

    # the same sites and hSNPs again as chromosome "21" (same model), interleaved
    chrom <- sites$chr[1]
    fits <- rbind(x@ab.fits, x@ab.fits[chrom,,drop=FALSE])
    rownames(fits)[nrow(fits)] <- '21'
    hsnps2 <- rbind(hsnps, data.table::copy(hsnps)[, chr := '21'])
    sites2 <- rbind(data.table::copy(sites)[, chr := '21'], sites)[c(1, 7, 2, 8, 3, 9, 4, 10, 5, 11, 6, 12)]
    two <- compute_ab_given_sites_and_training_data(sites2, training.hsnps=hsnps2, ab.fits=fits, quiet=TRUE)

    expect_equal(nrow(two), nrow(sites2))
    expect_identical(two$gp.mu, rep(one$gp.mu, each=2))
    expect_identical(two$gp.sd, rep(one$gp.sd, each=2))
})
