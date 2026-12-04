#' Bin a Cardinal dataset using modeled FWHM spacing
#'
#' Create a shared mass grid with [Cardinal::bin()], using a fitted FWHM model
#' to choose its resolution. Both individual-axis arrays and already aligned
#' experiments are binned explicitly.
#'
#' @param x A loaded Cardinal MSImagingArrays or MSImagingExperiment with no
#'   queued processing. Profile and centroided data are supported.
#' @param fwhmObj Model from [estimateFwhm()] or [useDefaultFwhm()]. Required
#'   unless `binResolution` is supplied.
#' @param binsPerFwhm Positive number of bins per modeled FWHM; default two.
#' @param binResolution Optional positive resolution in `binUnits`, overriding
#'   the FWHM model.
#' @param binUnits Grid units: `"ppm"` (default) or `"mz"` (absolute Da).
#' @param massRange Optional pair of positive masses in increasing order.
#'   Defaults to the range of all observed masses. Equal bounds are supported.
#' @param method Within-spectrum aggregation passed to Cardinal: sum (default),
#'   mean, max or min.
#' @param verbose Logical; show Cardinal binning messages.
#'
#' @details The resolution is the smallest predicted FWHM in the chosen units
#'   divided by `binsPerFwhm`, evaluated at 1,025 equally spaced probe masses
#'   plus available model knots in the requested range. This is a single scalar
#'   resolution, not a locally adaptive grid. The default half-FWHM spacing is
#'   provisional, not an established optimum or an estimate of mass accuracy.
#'   Use `binsPerFwhm = 4` for quarter-FWHM spacing.
#'
#'   The first centre is the lower range bound; the last is the first centre at
#'   or above the upper bound. Native half-bin matching can include observations
#'   just outside the requested range. For sum binning its tolerance is half the
#'   spacing (one quarter of the narrowest modeled FWHM with the default).
#'   Binning can combine observations and change downstream extraction results.
#'   It does not reconstruct profile signals or recalibrate measured masses.
#'
#'   Original masses and intensities are validated one spectrum at a time.
#'   The returned intensity storage is a lazy Cardinal/matter view; no full
#'   intensity matrix is materialized or source file overwritten. Use native
#'   Cardinal subsetting before calling to restrict pixels or runs. Execute any
#'   queued preprocessing explicitly with Cardinal::process() beforehand.
#'
#' @return A Cardinal MSImagingExperiment on the new shared mass grid, retaining
#'   pixel order and pixel metadata. `S4Vectors::metadata(result)$moleculaRBinning`
#'   records resolution, units, bins per FWHM, requested and actual grid ranges,
#'   aggregation method, probe count and resolution source.
#' @examples
#' x <- Cardinal::MSImagingExperiment(
#'     spectraData = list(intensity = matrix(c(2, 4, 3, 5), nrow = 2)),
#'     featureData = Cardinal::MassDataFrame(c(100, 100.02)),
#'     pixelData = Cardinal::PositionDataFrame(data.frame(x = 1:2, y = 1)),
#'     centroided = TRUE
#' )
#' model <- fwhm(function(mz) rep(0.1, length(mz)))
#' binned <- binByFwhm(x, model, binUnits = "mz")
#' Cardinal::mz(binned)
#' S4Vectors::metadata(binned)$moleculaRBinning
#' @seealso [aggregateSpectrum()], [Cardinal::bin()]
#' @md
#' @export
binByFwhm <- function(x, fwhmObj = NULL, binsPerFwhm = 2,
                      binResolution = NULL, binUnits = c("ppm", "mz"),
                      massRange = NULL, method = c("sum", "mean", "max", "min"),
                      verbose = FALSE) {
    if (!.msiIsObject(x)) {
        stop("x must be a Cardinal MSImagingArrays or MSImagingExperiment object.")
    }
    methods::validObject(x)
    if (length(ProtGenerics::processingData(x))) {
        stop("Run Cardinal::process() to execute queued preprocessing first.")
    }
    method <- match.arg(method)
    if (!is.logical(verbose) || length(verbose) != 1L || is.na(verbose)) {
        stop("verbose must be TRUE or FALSE.")
    }
    prepared <- .msiFwhmBins(x, fwhmObj, binsPerFwhm, binResolution,
                             binUnits, massRange, method, verbose)
    result <- prepared$data
    S4Vectors::metadata(result)$moleculaRBinning <- prepared$metadata
    result
}

# Build a lazy binned view for either Cardinal representation. Validate original
# observations before native summation could conceal invalid intensities.
.msiFwhmBins <- function(x, model, binsPerFwhm, resolution, units, massRange,
                          method = "sum", verbose = FALSE) {
    units <- match.arg(units, c("ppm", "mz"))
    if (!is.numeric(binsPerFwhm) || length(binsPerFwhm) != 1L ||
        !is.finite(binsPerFwhm) || binsPerFwhm <= 0) {
        stop("binsPerFwhm must be a positive finite number.")
    }
    if (is.null(resolution) && !inherits(model, "fwhm")) {
        stop("Binning requires fwhmObj or an explicit binResolution; no instrument model is assumed.")
    }
    measured <- c(Inf, -Inf)
    for (i in seq_len(.msiNumberOfPixels(x))) {
        spectrum <- .msiSpectrumVectors(x, i)
        .msiValidateMasses(spectrum$mz)
        .msiValidateIntensities(spectrum$intensity, spectrum$mz)
        if (length(spectrum$mz)) {
            measured <- c(min(measured[1], spectrum$mz), max(measured[2], spectrum$mz))
        }
    }
    if (any(!is.finite(measured))) {
        stop("At least one observed mass is required to bin spectra.")
    }
    if (is.null(massRange)) {
        massRange <- measured
    }
    if (!is.numeric(massRange) || length(massRange) != 2L ||
        any(!is.finite(massRange)) || any(massRange <= 0) || massRange[1] > massRange[2]) {
        stop("massRange must be two positive finite masses in increasing order.")
    }
    source <- "explicit binResolution"
    probes <- numeric()
    if (is.null(resolution)) {
        probes <- seq(massRange[1], massRange[2], length.out = 1025L)
        knots <- model$peaks
        if (is.numeric(knots)) {
            probes <- sort(unique(c(probes, knots[is.finite(knots) & knots >= massRange[1] & knots <= massRange[2]])))
        }
        widths <- getFwhm(model, probes)
        if (!is.numeric(widths) || length(widths) != length(probes) ||
            any(!is.finite(widths)) || any(widths <= 0)) {
            stop("fwhmObj must predict one positive finite FWHM for every diagnostic probe mass.")
        }
        resolution <- min(if (units == "ppm") widths / probes * 1e6 else widths) / binsPerFwhm
        source <- "minimum modeled FWHM over diagnostic probes / binsPerFwhm"
    }
    if (!is.numeric(resolution) || length(resolution) != 1L ||
        !is.finite(resolution) || resolution <= 0) {
        stop("binResolution must be a positive finite number.")
    }
    # Native seq() stops below an upper bound that is not an exact grid step.
    # Include the next centre, then trim any unneeded terminal bin. This also
    # anchors single-mass data at a centre rather than a shared half-bin edge.
    width <- if (units == "ppm") massRange[2] * resolution * 1e-6 else resolution
    paddedRange <- c(massRange[1], massRange[2] + width)
    if (!is.finite(paddedRange[2]) || paddedRange[2] <= massRange[2]) {
        stop("The diagnostic bin width cannot define a finite representable mass range.")
    }
    result <- Cardinal::bin(x, resolution = resolution, units = units,
                            mass.range = paddedRange, method = method, verbose = verbose)
    centres <- as.numeric(Cardinal::mz(result))
    last <- which(centres >= massRange[2])[1L]
    if (is.na(last)) {
        last <- length(centres)
    }
    result <- result[seq_len(last), , drop = FALSE]
    list(data = result, metadata = list(resolution = resolution, units = units,
        binsPerFwhm = binsPerFwhm, massRange = massRange, source = source,
        gridRange = range(Cardinal::mz(result)), withinSpectrum = method, probes = length(probes)))
}


