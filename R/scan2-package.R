#' scan2: Single Cell ANalysis 2
#'
#' Somatic mutation calling for single cell whole-genome sequencing, using a
#' spatial model of allele balance.
#'
#' @keywords internal
"_PACKAGE"

# Namespace directives. NAMESPACE is generated from these by roxygen2; edit
# here, then run roxygen2::roxygenise().
#
# Every function below was previously found on the search path because
# library(scan2) attaches the Depends packages (data.table, GenomicRanges,
# GenomeInfoDb and, through them, IRanges, S4Vectors and BiocGenerics). Each is
# imported from the package that provided it on that search path, so behavior
# is unchanged: e.g., start/end/width are the Bioconductor S4 generics, not
# stats::start. Importing them also lets the code run where only the namespace
# is loaded, such as plan(multisession) workers.
#
# R.utils is never called directly: data.table::fread() needs it to read .gz
# files. The gunzip import is only there so R CMD check counts it as used.
#
# Exports are declared with @export next to each function, S4 generic and
# class. Methods that scan2 adds to generics it does not own (show, summary)
# are exported here.

#' @useDynLib scan2, .registration = TRUE, .fixes = "C_"
#' @exportMethod show summary
#' @importFrom methods show
#' @importFrom R.utils gunzip
#' @importFrom BiocGenerics boxplot density image
#' @importFrom data.table := as.data.table copy data.table fread indices is.data.table melt rbindlist setcolorder setindex setkey setnames
#' @importFrom fastGHQuad ghQuad
#' @importFrom GenomeInfoDb seqlengths seqlevelsStyle
#' @importFrom GenomicRanges GRanges binnedAverage countOverlaps end flank mcolAsRleList reduce seqinfo "seqinfo<-" seqnames start width
#' @importFrom grDevices rgb
#' @importFrom graphics abline axis barplot hist layout legend lines matplot mtext par points polygon smoothScatter strwidth text
#' @importFrom IRanges IRanges cor median quantile sd
#' @importFrom methods as is new setClass setClassUnion setGeneric setMethod setValidity slot
#' @importFrom S4Vectors head tail
#' @importFrom stats approx approxfun binomial coef dbinom dmultinom glm lowess offset p.adjust pbinom poisson predict rbinom rmultinom rnbinom runif setNames
#' @importFrom utils read.table str
NULL
