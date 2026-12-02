#' Retain selected mass windows in an MSI experiment
#'
#' Keep all measured observations inside FWHM-dependent windows without
#' aligning spectra. This utility also works outside probability mapping.
#' @param x A centroided Cardinal MSI object with completed processing.
#' @param mzKeep Positive target masses; an empty vector retains no features.
#' @param fwhmObj A fitted or approximate [fwhm()] model.
#' @param searchFactor Number of Gaussian standard deviations on either side.
#' @param outfile Optional new backing-file prefix. Two files, with suffixes
#'   .mz.bin and .intensity.bin, must persist while the result is in use.
#' @return File-backed MSImagingArrays preserving all acquired pixels and
#'   their metadata. Boundaries are inclusive; no nearest-peak rounding occurs.
#' @seealso [normalizeIntensity()], [filterPeaks()], [superimposeNoise()]
#' @export
shrinkData <- function(x, mzKeep, fwhmObj, searchFactor = 3, outfile = NULL) {
    .msiCheckProcessing(x)
    if (!isTRUE(ProtGenerics::centroided(x))) {
        stop("shrinkData requires known centroided spectra.")
    }
    .msiValidateMasses(mzKeep)
    if (!inherits(fwhmObj, "fwhm")) {
        stop("fwhmObj must be an fwhm model.")
    }
    if (!is.numeric(searchFactor) || length(searchFactor) != 1L ||
        !is.finite(searchFactor) || searchFactor <= 0) {
        stop("searchFactor must be positive and finite.")
    }
    widths <- getFwhm(fwhmObj, mzKeep)
    queries <- .msiBatchQueries(mzKeep, widths, "sum")
    tolerance <- queries$tolerance * searchFactor / 3
    transform <- function(spectrum, pixel) {
        keep <- rep(FALSE, length(spectrum$mz))
        for (i in seq_along(queries$mz)) {
            keep <- keep | abs(spectrum$mz - queries$mz[i]) <= tolerance[i]
        }
        list(mz = spectrum$mz[keep], intensity = spectrum$intensity[keep])
    }
    .msiRewriteSpectra(
        x, transform, outfile, "moleculaR mass window selection",
        list(
            mzKeep = mzKeep, fwhm = widths, searchFactor = searchFactor,
            rule = "inclusive mass intervals; all observations"
        )
    )
}

#' @rdname shrinkData
#' @export
.shrinkData <- function(x, mzKeep, fwhmObj, searchFactor = 3, outfile = NULL) {
    shrinkData(x, mzKeep, fwhmObj, searchFactor, outfile)
}
