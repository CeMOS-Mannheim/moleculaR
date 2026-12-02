#' Batch Analyte detection in an MSI dataset
#'
#' This applies `moleculaR::searchAnalyte` on a given MSI dataset against a vector of provided m/z values representing
#' analytes of interest.
#'
#' @param spData A native Cardinal `MSImagingArrays` or `MSImagingExperiment`,
#' @param fwhmObj an S3 object of type `fwhm` with the estimated fwhm data.
#' @param spwin optional, an object of type `owin`. If not given the function tries to generate the
#' spatial window out of the coordinates of all points of the dataset stored in `spData` (default behavior).
#' @param m a numeric vector of m/z values of interest.
#' @param numCores Number of workers. Cardinal uses serial execution by default
#'   and a cross-platform BiocParallel SnowParam for values greater than one.
#' @param wMethod wighting method; c("Gaussian", "sum", "max", "mean").
#' @param verifiedMasses an optional numeric vector of m/z values that are (externally) verified to
#' be real molecular entities with a certain confidence, ex. 'mz' column of a METASPACE
#' annotation result.
#' @param confirmedOnly if `TRUE`, returns detections only if confirmed by `verifiedMasses`.
#' @param verbose Logical; show pixel-block progress for Cardinal input.
#' @param chunkSize Cardinal input only: positive integer number of pixels per
#'   block. NULL uses Cardinal's configured chunk size or number of chunks.
#' @param BPPARAM Cardinal input only: optional BiocParallel backend. Leave
#'   numCores at one when supplying this argument. Caller-started backends stay
#'   running; backends started by this call are stopped on exit.
#' @param cache Cardinal input only: optional unlocked environment storing the
#'   last sparse extraction. Reuse requires identical data, processing, run/ROI,
#'   masses, widths, method and backing-file statistics. Keep backing files
#'   immutable; clear the environment after external edits preserving timestamps.
#'
#' @details Cardinal spectra are read once per batch in pixel blocks. Extraction
#'   follows [searchAnalyte()] including strict inclusive mass windows and the
#'   representation-specific mean denominator. Input order and duplicate masses
#'   are preserved in detected-analyte metadata. NA targets are skipped; other
#'   invalid masses and invalid FWHM predictions raise errors. Out-of-range
#'   centres are evaluated when their windows overlap measured peaks. Empty or
#'   undetected batches return an empty ppp. Output memory grows with detections;
#'   no complete spectral or dense pixel-by-query matrix is constructed.
#'
#' @return An analyte point patter of type `ppp` and `analytePointPattern` containing all analyte hits identified in the
#' MSI dataset `spData` for the specified m/z values in `m` taking into account the `fwhm` information.
#'
#' @export
#'

batchAnalyteSearch <- function(spData, fwhmObj, spwin = NA, m,
                               numCores = 1L, wMethod = "Gaussian", verifiedMasses = NA,
                               confirmedOnly = FALSE, verbose = TRUE,
                               chunkSize = NULL, BPPARAM = NULL, cache = NULL) {
    .searchCardinalAnalytes(
        spData, fwhmObj, spwin, m, numCores, wMethod,
        verifiedMasses, confirmedOnly, verbose, chunkSize, BPPARAM, cache
    )
}
