#' Create a molecular probability map directly from MSI data
#'
#' Detect one target mass and calculate its molecular probability map in one
#' call. Supply a native Cardinal dataset and an FWHM model that you have already
#' estimated or selected. MPM reads the target width from that model, extracts
#' the analyte point pattern with [searchAnalyte()], and passes the pattern to
#' [probMap()].
#'
#' @param spData A known-centroided Cardinal `MSImagingArrays` or
#'   `MSImagingExperiment` object. Select one run and spatial z plane, and finish
#'   any queued preprocessing, before calling this function. File-backed spectra
#'   stay file-backed; a complete spectral matrix is not created.
#' @param fwhmObj An `fwhm` model returned by [estimateFwhm()], [useDefaultFwhm()]
#'   or [fwhm()]. The model is evaluated at `m` using [getFwhm()]. MPM does not
#'   estimate peak widths from the MSI dataset itself.
#' @param m One positive, finite target m/z value, in Da. The target is used as
#'   supplied and is not snapped to the nearest observed mass.
#' @param spwin An optional `spatstat` window of class `owin` containing every
#'   acquired pixel centre. By default, [searchAnalyte()] constructs the window
#'   from all acquired pixels, including those without target signal.
#' @param wMethod How to combine measured peaks in the target mass window:
#'   `"Gaussian"` (default), `"sum"`, `"mean"` or `"max"`. See [searchAnalyte()]
#'   for the inclusive three-sigma window and representation-specific means.
#' @param verifiedMasses Optional numeric vector of externally verified masses.
#'   Filter any annotation table to the intended confidence level before
#'   supplying its masses. A matching mass does not establish a chemical identity.
#' @param confirmedOnly If `TRUE`, retain the target only when its mass matches
#'   `verifiedMasses` under the extraction tolerance. Defaults to `FALSE`.
#' @param metaData Optional named list of target identifiers passed unchanged to
#'   [searchAnalyte()], for example `list(label = "target of interest")`.
#' @param verbose If `TRUE` (default), print readable progress signposts with
#'   `cat()` as the target width is evaluated, the point pattern is extracted,
#'   and the probability map is calculated. `FALSE` suppresses these signposts
#'   and bandwidth-selection progress, while retaining scientific warnings.
#' @param ... Additional arguments passed to [probMap()], such as `bw`,
#'   `bwMethod`, `seed`, `reference`, `edgeCorrection`, `pvalThreshold`,
#'   `pvalCorrection` and `diagPlots`. Mapping defaults come directly from
#'   `probMap()`: currently a fixed bandwidth of 2.25 coordinate units. Use
#'   `bw = "auto"` or `bwMethod = "scott"` to request automatic selection.
#'
#' @details
#' The function performs the same extraction and statistical calculations as
#' `probMap(searchAnalyte(m, getFwhm(fwhmObj, m), spData), ...)`, with the supplied
#' extraction options applied to `searchAnalyte()`. There is no intensity
#' standardization or automatic normalization. To compare repeated runs, supply
#' the same `seed` and the same mapping settings.
#'
#' If extraction finds no positive signal, or annotation confirmation removes
#' the target, MPM stops with a clear error before attempting spatial analysis.
#' The existing warning about fewer than 100 detected points is retained.
#'
#' @return A `molProbMap` object, ready for `plot(result, what = "MPM")`.
#'   `result$sppMoi` contains the point pattern actually used for mapping;
#'   optional edge correction can erode its window. `result$bw` records the
#'   fixed or selected bandwidth. The dataset itself is not stored in the result.
#' @seealso [CPPM()], [searchAnalyte()], [probMap()]
#' @examples
#' example <- readExampleData()
#' # Use a measured model when available; this example supplies an approximation.
#' result <- MPM(example$msData, example$fwhmObj, m = 788.5447,
#'               seed = 1, verbose = FALSE)
#' plot(result, what = "MPM")
#' # Inspect the internally extracted pattern and the bandwidth used:
#' result$sppMoi$n
#' result$bw
#' # Automatic bandwidth selection can be requested explicitly:
#' # result <- MPM(example$msData, example$fwhmObj, m = 788.5447,
#' #               bw = "auto", seed = 1)
#' @md
#' @export
MPM <- function(spData, fwhmObj, m, spwin = NA, wMethod = "Gaussian",
                verifiedMasses = NA, confirmedOnly = FALSE,
                metaData = list(), verbose = TRUE, ...) {
    .mapWorkflowFlag(verbose, "verbose")
    if (!is.numeric(m) || length(m) != 1L || !is.finite(m) || m <= 0) {
        stop("m must be one positive finite target m/z value.")
    }
    .mapWorkflowStep(verbose, "MPM", 1, 3, "Reading the target width from the supplied FWHM model.")
    width <- getFwhm(fwhmObj, m)
    .mapWorkflowStep(verbose, "MPM", 2, 3, "Extracting the target analyte point pattern.")
    pattern <- searchAnalyte(m, width, spData, wMethod = wMethod, spwin = spwin,
        verifiedMasses = verifiedMasses, confirmedOnly = confirmedOnly, metaData = metaData)
    if (!pattern$n) {
        stop("No analyte signal was detected for this target and confirmation setting.")
    }
    .mapWorkflowStep(verbose, "MPM", 3, 3, "Calculating the molecular probability map.")
    result <- probMap(pattern, verbose = verbose, ...)
    .mapWorkflowComplete(result, verbose, "MPM")
    result
}
