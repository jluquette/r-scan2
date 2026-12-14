#' Artifact mutation signatures for signature-based rescue
#'
#' Mutation spectra of the artifacts that SCAN2 filters, used by
#' [mutsig_rescue()] as the default `artifact.sigs`. They were derived from 52
#' human neurons in Luquette et al. 2022.
#'
#' @format Named numeric vectors of channel probabilities that sum to 1:
#' * `snv.artifact.signature.v3`: 96 values, one per SBS96 channel (see
#'   [sbs96()]), named like `"ACA:C>A"`.
#' * `indel.artifact.signature.v1`: 83 values, one per ID83 channel (see
#'   [id83()]), named like `"1:Del:C:0"`.
#'
#' Other signatures can be given to [mutsig_rescue()] in the same format, as
#' made by `as_spectrum(sbs96(x))` or `as_spectrum(id83(x))` (see
#' [as_spectrum()]).
#' Load them with `utils::data()`: scan2's own [data()] generic, for SCAN2
#' objects, hides `utils::data()` once scan2 is attached.
#' @source Luquette et al. 2022.
#' @family mutation signatures and signature-based rescue
#' @template ai-note
#' @examples
#' utils::data(snv.artifact.signature.v3)
#' head(sort(snv.artifact.signature.v3, decreasing=TRUE))
#' utils::data(indel.artifact.signature.v1)
#' sum(indel.artifact.signature.v1)
#' @name artifact_signatures
#' @aliases snv.artifact.signature.v3 indel.artifact.signature.v1
#' @docType data
#' @keywords datasets
NULL
