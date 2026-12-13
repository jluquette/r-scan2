# Build the production-mode (mimic_legacy: false) integrated table for a
# legacy test dataset, exactly as testpipe(legacy=FALSE,
# rebuild.integrated.table=TRUE) builds it: config with mimic_legacy: false,
# tiling of a single worker (results do not depend on the number of workers).
#
# Usage (from the repository root, package installed):
#   Rscript data-raw/legacy_test_data/build_production_integrated_table.R <legacy_tiny|legacy_chr22> .
#
# Writes inst/extdata/<test set>_production_integrated_table.tab.gz (+ .tbi).
# Building needs the hs37d5 BSgenome and SigProfilerMatrixGenerator (GRCh37);
# shipping the result lets CI test production mode without them.
args <- commandArgs(trailingOnly = TRUE)
td <- args[1]
extdata <- file.path(args[2], "inst", "extdata")
fpath <- function(x) file.path(extdata, paste0(td, "_", x))

suppressPackageStartupMessages(library(scan2))
n.cores <- max(1L, as.integer(parallelly::availableCores()) - 1L)
if (n.cores > 1) future::plan(future::multicore, workers = n.cores)

config <- yaml::read_yaml(fpath("config.yaml"))
config$mimic_legacy <- FALSE
config.path <- tempfile(fileext = ".yaml")
yaml::write_yaml(config, config.path)

dummy.object <- make.scan(config.path = config.path)
x <- make.integrated.table(dummy.object = dummy.object,
    mmq60.tab = fpath("mmq60.tab.gz"), mmq1.tab = fpath("mmq1.tab.gz"),
    phased.vcf = fpath("phase_info.tab.gz"), panel = fpath("cross_sample_panel.tab.gz"),
    grs.for.parallelization = analysis.set.tiling.for.parallelization(dummy.object, n.cores = 1))

out.gz <- fpath("production_integrated_table.tab.gz")
tmp <- tempfile()
write.integrated.table(inttab = x$gatk, out.tab = tmp, out.tab.gz = out.gz, overwrite = TRUE)
unlink(tmp)
cat("built", out.gz, ":", nrow(x$gatk), "rows,", ncol(x$gatk), "columns\n")
