# Records the baselines compared by tests/testthat/test-baselines.R.
#
# Run from the package root, with the package installed, on x86-64 (the
# legacy FDRs differ on arm64; see tests/testthat/helper-scan2.R):
#
#   Rscript data-raw/test_baselines/record_test_baselines.R [legacy_tiny|legacy_chr22|hg38_tiny|all] [downstream]
#
# With "downstream", only the downstream baselines are recorded.
#
# Re-record only when a change to results is intended, and say why in the
# commit message. Outputs must not depend on the number of workers (the
# tiling is pinned by testpipe()), so any core count gives the same baseline.

args <- commandArgs(trailingOnly=TRUE)
which <- if (length(args) == 0) "legacy_tiny" else args[1]
test.sets <- if (which == "all") c("legacy_tiny", "legacy_chr22", "hg38_tiny") else which

if (!identical(R.version$arch, "x86_64"))
    stop("record baselines on x86-64 only")

library(scan2)
source(file.path("tests", "testthat", "helper-scan2.R"))   # test_platform(), downstream_outputs()
n.cores <- max(1L, as.integer(parallelly::availableCores()) - 1L)
outdir <- file.path("tests", "testthat", "baselines")
dir.create(outdir, showWarnings=FALSE, recursive=TRUE)

only.downstream <- length(args) > 1 && args[2] == "downstream"
for (test.data in if (only.downstream) character(0) else test.sets) {
    for (legacy in c(TRUE, FALSE)) {
        mode <- if (legacy) "legacy" else "production"
        cat("Recording", test.data, mode, "mode with", n.cores, "workers\n")
        # Rebuild the integrated table so the baseline reflects the current
        # table-building code; the tests check that the prebuilt tables give
        # the same result.
        x <- testpipe(test.data=test.data, legacy=legacy, n.cores=n.cores,
            rebuild.integrated.table=TRUE)
        x@package.version <- "baseline"
        # results are compared exactly only on the platform that recorded them
        attr(x, "test.platform") <- test_platform()
        path <- file.path(outdir, paste0(test.data, "_", mode, ".rds"))
        saveRDS(x, path, compress="xz")
        cat("Wrote", path, "(", round(file.size(path) / 1024), "KB )\n")
    }
}

# Downstream baselines (production mode only): summary, write_vcf() table,
# accessors and AB model fits; compared by test-downstream-baselines.R.
Sys.setenv(SCAN2_TEST_CORES=n.cores)
for (test.data in test.sets) {
    cat("Recording", test.data, "downstream outputs\n")
    x <- downstream_outputs(test.data)
    attr(x, "test.platform") <- test_platform()
    path <- file.path(outdir, paste0(test.data, "_production_downstream.rds"))
    saveRDS(x, path, compress="xz")
    cat("Wrote", path, "(", round(file.size(path) / 1024), "KB )\n")
}
