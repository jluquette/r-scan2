# Rebuild the distributed integrated table (and resampling details) for a
# legacy test dataset using the current code.
# Usage (from the repository root): Rscript rebuild_integrated_table.R <legacy_tiny|legacy_chr22> .
args <- commandArgs(trailingOnly = TRUE)
td <- args[1]
extdata <- file.path(args[2], "inst", "extdata")
fpath <- function(x) file.path(extdata, paste0(td, "_", x))

suppressPackageStartupMessages(library(scan2))
set.seed(1)
dummy.object <- make_scan(config.path = fpath("config.yaml"))
x <- make_integrated_table(dummy.object = dummy.object,
    mmq60.tab = fpath("mmq60.tab.gz"), mmq1.tab = fpath("mmq1.tab.gz"),
    phased.vcf = fpath("phase_info.tab.gz"), panel = fpath("cross_sample_panel.tab.gz"))

# write_integrated_table(overwrite=TRUE) does not forward overwrite to bgzip
unlink(fpath(c("integrated_table.tab.gz", "integrated_table.tab.gz.tbi")))
tmp <- tempfile()
write_integrated_table(inttab = x$gatk, out.tab = tmp,
    out.tab.gz = fpath("integrated_table.tab.gz"), overwrite = TRUE)
unlink(tmp)

resampling.details <- x$resampling.details
save(resampling.details, file = fpath("resampling_details.rda"))
cat("rebuilt", td, ":", nrow(x$gatk), "rows,", ncol(x$gatk), "columns\n")
