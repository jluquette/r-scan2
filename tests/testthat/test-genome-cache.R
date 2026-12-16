# genome_string_to_seqinfo_object() and genome_string_to_chroms() keep their
# answers for the R session. A kept answer must equal a fresh one, and a
# caller's own Seqinfo must not be answered from the cache.

test_that("cached genome lookups equal fresh ones", {
    for (genome in c('hs37d5', 'hg38', 'mm10')) {
        rm(list=ls(scan2:::genome_cache), envir=scan2:::genome_cache)
        sqi <- genome_string_to_seqinfo_object(genome)
        groups <- c('auto', 'sex', 'circular', 'all')
        fresh <- lapply(groups, function(g) genome_string_to_chroms(genome, group=g))
        # the same calls again, now from the cache
        expect_identical(genome_string_to_seqinfo_object(genome), sqi)
        for (i in seq_along(groups)) {
            expect_identical(genome_string_to_chroms(genome, group=groups[i]), fresh[[i]])
            # an explicit Seqinfo is computed, not cached
            expect_identical(genome_string_to_chroms(genome, sqi=sqi, group=groups[i]), fresh[[i]])
        }
    }
})

test_that("an explicit Seqinfo is not answered from the cache", {
    rm(list=ls(scan2:::genome_cache), envir=scan2:::genome_cache)
    hs <- genome_string_to_chroms('hs37d5', group='auto')
    # hg38's UCSC style gives 'chr' names even when the genome string is hs37d5
    ucsc <- genome_string_to_chroms('hs37d5', sqi=genome_string_to_seqinfo_object('hg38'), group='auto')
    expect_identical(ucsc, paste0('chr', hs))
    expect_identical(genome_string_to_chroms('hs37d5', group='auto'), hs)
    expect_false(any(grepl('^chroms:.*hg38', ls(scan2:::genome_cache))))
})
