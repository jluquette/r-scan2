# read_tabix_data() reads with htslib (src/tabix_read.c) by default. It must
# give the same table as the original reader, which runs tabix and cut through
# system() and is selected with options(scan2.tabix.reader='system').

both_readers <- function(...) {
    read <- function(mode) withr::with_options(list(scan2.tabix.reader=mode), read_tabix_data(...))
    list(system=read('system'), htslib=read('htslib'))
}

test_that("compiled tabix reader gives the same tables as the system() reader", {
    skip_if(!nzchar(Sys.which('tabix')), 'tabix is not installed')
    it <- system.file('extdata', 'hg38_tiny_integrated_table.tab.gz', package='scan2')
    bc <- system.file('extdata', 'hg38_tiny_sc_binned_counts.tab.gz', package='scan2')
    whole <- read_tabix_data(it)
    chr <- whole$chr[1]
    mid <- whole$pos[nrow(whole) %/% 2]
    cases <- list(
        whole=list(path=it),
        region=list(path=it, region=GenomicRanges::GRanges(chr, IRanges::IRanges(whole$pos[1], mid))),
        columns=list(path=it, region=GenomicRanges::GRanges(chr, IRanges::IRanges(whole$pos[1], mid)),
            colClasses=c('character', 'integer', 'NULL', 'character', 'NULL', 'character')),
        no_rows=list(path=it, region=GenomicRanges::GRanges(chr, IRanges::IRanges(1, 2))),
        missing_chrom=list(path=it, region=GenomicRanges::GRanges('chrUn_nope', IRanges::IRanges(1, 1e6))),
        binned_counts=list(path=bc),
        # the deletion chr22:30014502 CT>C overlaps 30014503: tabix returns it
        # for both regions, but it belongs only to the first
        indel_before=list(path=it, region=GenomicRanges::GRanges('chr22', IRanges::IRanges(30000000, 30014502))),
        indel_after=list(path=it, region=GenomicRanges::GRanges('chr22', IRanges::IRanges(30014503, 30065401))))
    for (nm in names(cases)) {
        r <- do.call(both_readers, cases[[nm]])
        expect_identical(r$htslib, r$system, label=nm)
    }
    expect_gt(nrow(whole), 0)

    # each record is read for exactly one of two adjacent regions
    before <- read_tabix_data(it, region=GenomicRanges::GRanges('chr22', IRanges::IRanges(30000000, 30014502)))
    after <- read_tabix_data(it, region=GenomicRanges::GRanges('chr22', IRanges::IRanges(30014503, 30065401)))
    expect_true(30014502 %in% before$pos)
    expect_false(30014502 %in% after$pos)
    expect_identical(rbind(before, after), whole[pos >= 30000000 & pos <= 30065401])
})

test_that("compiled tabix reader splits large reads into fread() chunks", {
    it <- system.file('extdata', 'hg38_tiny_integrated_table.tab.gz', package='scan2')
    header <- read_tabix_data(it)[0]
    lines <- .Call(scan2:::C_tabix_read_chunks, it, NULL, NULL,
        paste(colnames(header), collapse='\t'), 7, 0L, NA_real_, NA_real_, PACKAGE='scan2')
    n <- lines[[1]]
    expect_length(lines[[2]], ceiling(n / 7))
    parsed <- do.call(rbind, lapply(lines[[2]], function(ch) data.table::fread(text=ch, header=TRUE)))
    expect_identical(parsed, read_tabix_data(it))
})
