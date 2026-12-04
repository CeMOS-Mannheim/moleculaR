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
#' @param validate Logical; default FALSE. If TRUE, read and validate all
#'   original spectra before binning: masses must be positive and finite, and
#'   intensities must be finite, non-negative and match the mass-vector lengths.
#'   This optional moleculaR policy adds a full read of the input spectra.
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
#'   By default, no intensity values are read by the wrapper. With an explicit
#'   `massRange`, no mass values are read by the wrapper either. Without it,
#'   only masses are read to determine the range across all spectra (the shared
#'   mass axis of an experiment is read once). Cardinal handles construction
#'   and subsequent access to the binned view. Use `validate = TRUE` to request
#'   the additional original-spectrum checks, one spectrum at a time.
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
                      verbose = FALSE, validate = FALSE) {
    if (!.msiIsObject(x)) {
        stop("x must be a Cardinal MSImagingArrays or MSImagingExperiment object.")
    }
    if (length(ProtGenerics::processingData(x))) {
        stop("Run Cardinal::process() to execute queued preprocessing first.")
    }
    method <- match.arg(method)
    if (!is.logical(verbose) || length(verbose) != 1L || is.na(verbose)) {
        stop("verbose must be TRUE or FALSE.")
    }
    prepared <- .msiFwhmBins(x, fwhmObj, binsPerFwhm, binResolution,
                             binUnits, massRange, method, verbose, validate)
    result <- prepared$data
    S4Vectors::metadata(result)$moleculaRBinning <- prepared$metadata
    result
}

# Build a lazy binned view for either Cardinal representation. Diagnostics opt
# into original-spectrum validation; the public wrapper defers to Cardinal.
.msiFwhmBins <- function(x, model, binsPerFwhm, resolution, units, massRange,
                          method = "sum", verbose = FALSE, validate = FALSE) {
    units <- match.arg(units, c("ppm", "mz"))
    if (!is.logical(validate) || length(validate) != 1L || is.na(validate)) {
        stop("validate must be TRUE or FALSE.")
    }
    if (!is.numeric(binsPerFwhm) || length(binsPerFwhm) != 1L ||
        !is.finite(binsPerFwhm) || binsPerFwhm <= 0) {
        stop("binsPerFwhm must be a positive finite number.")
    }
    if (is.null(resolution) && !inherits(model, "fwhm")) {
        stop("Binning requires fwhmObj or an explicit binResolution; no instrument model is assumed.")
    }
    if (validate || is.null(massRange)) {
        arrays <- methods::is(x, "MSImagingArrays")
        masses <- Cardinal::mz(x)
        if (!arrays) {
            masses <- as.numeric(masses)
            if (validate) .msiValidateMasses(masses)
        }
        measured <- c(Inf, -Inf)
        # A shared axis needs only one range calculation. Read intensity values
        # only when validation is explicitly requested, retaining bounded memory.
        n <- if (arrays || validate) .msiNumberOfPixels(x) else 1L
        for (i in seq_len(n)) {
            mz <- if (arrays) as.numeric(masses[[i]]) else masses
            if (validate) {
                if (arrays) .msiValidateMasses(mz)
                intensity <- if (arrays) as.numeric(Cardinal::intensity(x)[[i]]) else
                    as.numeric(Cardinal::intensity(x)[, i])
                .msiValidateIntensities(intensity, mz)
            }
            if (is.null(massRange) && length(mz)) {
                measured <- c(min(measured[1], mz), max(measured[2], mz))
            }
        }
        if (is.null(massRange)) {
            if (any(!is.finite(measured))) {
                stop("At least one observed mass with a finite range is required to bin spectra.")
            }
            massRange <- measured
        }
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


