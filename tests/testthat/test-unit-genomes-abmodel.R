# Minimal-input unit tests: genome helpers (genomes.R) and allele balance
# model helpers (fitting.R). They pin CURRENT behavior on degenerate inputs;
# see test-unit-fdr.R.

dt <- data.table::data.table
genome_object <- function(genome, sex="female") {
    x <- methods::new("SCAN2")
    x@genome.string <- genome
    x@sex <- sex
    x
}

test_that("get_gbp_by_genome(): diploid autosomal Gb; -1 with warnings otherwise", {
    gbp <- vapply(c("hs37d5", "hg38", "mm10"), function(g) get_gbp_by_genome(genome_object(g)), numeric(1))
    expect_equal(unname(gbp), c(5.845001134, 5.992002452, 4.936158956))
    expect_warning(expect_warning(expect_warning(r <- get_gbp_by_genome(genome_object("hg19")),
        "gbp not yet implemented for genome hg19"), "placeholder"), "DO NOT USE")
    expect_equal(r, -1)
})

test_that("haploid_chroms(): X and Y for males, NULL for females", {
    expect_null(haploid_chroms(genome_object("hg38")))
    expect_equal(haploid_chroms(genome_object("hg38", "male")), c("chrX", "chrY"))
    expect_equal(haploid_chroms(genome_object("hs37d5", "male")), c("X", "Y"))
    expect_equal(haploid_chroms(genome_object("mm10", "male")), c("chrX", "chrY"))
    expect_error(haploid_chroms(genome_object("hg19")), "unsupported genome string hg19")
})

test_that("genome_string_to_chroms() names and groups", {
    expect_equal(genome_string_to_chroms("hs37d5"), as.character(1:22))
    expect_equal(genome_string_to_chroms("hg38", group="sex"), c("chrX", "chrY"))
    expect_error(genome_string_to_chroms("hg19"), "unsupported genome string")
})

test_that("analysis_set_tiling_helper() splits evenly and handles no regions", {
    tiles <- analysis_set_tiling_helper(GenomicRanges::GRanges("1", IRanges::IRanges(1, 25)), tilewidth=10, quiet=TRUE)
    expect_equal(GenomicRanges::width(tiles), c(8L, 8L, 9L))   # equal widths, not 10 10 5
    expect_length(analysis_set_tiling_helper(GenomicRanges::GRanges(), tilewidth=10, quiet=TRUE), 0)
})

test_that("abmodel_downsample_hsnps() keeps whole tiles", {
    h <- dt(pos=1:250, phased.hap1=1L, phased.hap2=1L)
    expect_equal(nrow(abmodel_downsample_hsnps(h, n.tiles=NULL, verbose=FALSE)), 250L)
    # 3 tiles of 100, 100 and 50 SNPs; with seed 1, tiles 1 and 2 are kept
    r <- abmodel_downsample_hsnps(data.table::copy(h), n.tiles=2, verbose=FALSE)
    expect_equal(unique(r$tile.id), 1:2)
    expect_equal(nrow(r), 200L)
    # more tiles requested than exist: all SNPs
    expect_equal(nrow(abmodel_downsample_hsnps(data.table::copy(h), n.tiles=10, verbose=FALSE)), 250L)
    # unguarded: no SNPs
    expect_warning(expect_error(abmodel_downsample_hsnps(h[0], n.tiles=2, verbose=FALSE),
        "vector size cannot be infinite"), "no non-missing arguments to max")
})

test_that("abmodel_shrink_parameter_space() orders b < d and logs b and d", {
    s <- data.frame(a=c(1, 2, 3), b=c(100, 1000, 10), c=c(0, 0, 0), d=c(10, 10, 1000), logp=c(-1, -2, -3))
    # the best 2 rows both have b > d, so (a, b) and (c, d) swap
    r <- abmodel_shrink_parameter_space(s, top.n=2)
    expect_equal(colnames(r), c("a", "b", "c", "d"))
    expect_equal(unname(r), cbind(c(0, 0), c(1, 1), c(1, 2), c(2, 3)))
    # top.n=1: each range is a single point
    r <- abmodel_shrink_parameter_space(s, top.n=1)
    expect_equal(r[1, ], r[2, ])
})
