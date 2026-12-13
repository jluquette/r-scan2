# AB model covariates for a legacy test dataset. Mirrors parklab/SCAN2
# snakemake/scripts/abmodel_covariates.R (rule sensitivity_abmodel_covariates_scatter),
# run on one core over all chr22 covariate windows.
# Usage (from the repository root): Rscript abmodel_covariates.R <legacy_tiny|legacy_chr22> . <dir with covariate_windows.bed.gz from gen_depth_inputs.sh>
args <- commandArgs(trailingOnly = TRUE)
td <- args[1]
extdata <- file.path(args[2], "inst", "extdata")
outdir <- file.path(args[2], "inst", "extdata")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

integrated.table.path <- file.path(extdata, paste0(td, "_integrated_table.tab.gz"))
abfits.path <- file.path(extdata, paste0(td, "_fits.rda"))
bed.path <- file.path(args[3], "covariate_windows.bed.gz")
sc.sample <- "h25"
genome.string <- "hs37d5"
out.tab <- file.path(outdir, paste0(td, "_abmodel_covariates.tab"))
out.tab.gz <- paste0(out.tab, ".gz")
unlink(c(out.tab, out.tab.gz, paste0(out.tab.gz, ".tbi")))

suppressMessages(library(scan2))
suppressMessages(library(Rsamtools))
suppressMessages(library(future))
suppressMessages(library(progressr))
plan(sequential)

ab.fits <- get(load(abfits.path))

sens.regions <- data.table::fread(bed.path)
colnames(sens.regions) <- c('chr', 'start', 'end')
sens.regions$end <- sens.regions$end - 1

gr.sens.regions <- GenomicRanges::GRanges(seqnames = sens.regions$chr,
    ranges = IRanges::IRanges(start = sens.regions$start, end = sens.regions$end),
    seqinfo = genome_string_to_seqinfo_object(genome.string))

grs.for.para <- analysis_set_tiling_for_parallelization_helper(
    regions = GenomicRanges::reduce(gr.sens.regions), total.tiles = 10)

with_progress({
    handlers(handler_newline())
    abmodel <- compute_spatial_sensitivity_abmodel(
        single.cell.id = sc.sample, ab.fits = ab.fits,
        integrated.table.path = integrated.table.path,
        grs.for.sens = gr.sens.regions, grs.for.parallelization = grs.for.para,
        genome.string = genome.string)
}, enable = TRUE)

colnames(abmodel)[1] <- "#chr"
data.table::fwrite(abmodel, file = out.tab, sep = "\t", col.names = TRUE)
Rsamtools::bgzip(out.tab, out.tab.gz)
Rsamtools::indexTabix(file = out.tab.gz, format = 'bed', comment = '#')
unlink(out.tab)
cat("wrote", out.tab.gz, nrow(abmodel), "rows\n")
