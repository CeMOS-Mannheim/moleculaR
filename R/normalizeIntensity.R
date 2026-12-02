#' Normalize Intensity
#'
#' This normalizes spectral intensities based on a number of different methods.
#'
#' @param x A native Cardinal MSImagingArrays or MSImagingExperiment object.
#' @param method The normalization method, one of
#' c('medianFoldChange', 'RMS', 'TIC', 'median', 'IS').
#' @param meanMethod Reference aggregation for medianFoldChange: mean, median or sum.
#' @param mz A numeric, the m/z value of the internal standard (IS) -
#' only relevant for `method='IS'`.
#' @param tol A numeric, the absolute tolerance for m/z (in Da) -
#' only relevant for `method='IS'`.
#' @param scale Native input only: positive output scale, or NA for Cardinal's
#'   defaults (maximum spectrum length/shared feature count for TIC/RMS, one
#'   otherwise). Use one for division-only normalization.
#' @param zeroAsMissing Native medianFoldChange only: interpret shared zeros as
#'   absent centroid peaks (TRUE), or explicitly observed zeros (FALSE).
#' @param outfile Native input only: new intensity backing file. Defaults to
#'   temporary session storage. Keep this file and the original m/z source files
#'   accessible, or provide a persistent destination. Existing paths are refused.
#' @param featureChunkSize Optional feature rows per reference block for native
#'   medianFoldChange. The default targets Cardinal's byte budget, or 16 MiB.
#' @param BPPARAM Optional native BiocParallel backend; serial by default.
#' @param verbose Logical; show native processing progress.
#'
#' @details
#' Native TIC, RMS and reference scaling use the same exported matter rescaling
#' functions as Cardinal. Empty/all-zero spectra remain zero. Non-finite inputs
#' and undefined nonzero-spectrum factors raise errors. IS uses the nearest
#' reference within tol on a sorted mass axis; absent/zero standards yield zero
#' spectra, following Cardinal's zero-reference policy. It does not apply the
#' legacy median imputation. Default TIC/RMS scales differ from legacy values.
#' Factors are recorded in pixelData and completed processing in Cardinal history.
#' Existing queued preprocessing must be processed explicitly before this call.
#'
#' Native medianFoldChange requires aligned centroided MSImagingExperiment data.
#' Reference-zero features are excluded from ratios; zeroAsMissing controls the
#' interpretation of other zeros. Arrays are never aligned implicitly.
#'
#' @return
#' Native input returns the same Cardinal class with completed, file-backed
#' intensities in a new backing file.
#'
#' @references
#' 1. Veselkov, Kirill, et al. "BASIS: High-performance bioinformatics platform for processing of large-scale mass
#'    spectrometry imaging data in chemically augmented histology." Scientific reports 8.1 (2018): 1-11.
#' 2. Deininger, Sören-Oliver, et al. "Normalization in MALDI-TOF imaging datasets of proteins: practical
#'    considerations." Analytical and bioanalytical chemistry 401.1 (2011): 167-181.
#'
#'
#' @export
#' @md
#'

normalizeIntensity <- function(x, method, meanMethod = "mean", mz = NULL, tol = NULL,
                               scale = NA_real_, zeroAsMissing = TRUE, outfile = NULL,
                               featureChunkSize = NULL, BPPARAM = NULL, verbose = FALSE) {
    .normalizeCardinal(x, method, meanMethod, mz, tol, scale, zeroAsMissing,
                       outfile, featureChunkSize, BPPARAM, verbose)
}
