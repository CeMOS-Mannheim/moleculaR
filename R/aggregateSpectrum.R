#' Aggregate spectra over a region of interest
#'
#' Compute a mean, sum or maximum spectrum from selected acquired pixels of a
#' Cardinal dataset. Individual-axis arrays use a temporary diagnostic bin grid;
#' shared-axis experiments retain their existing features. The result can be passed to [focusPlot()]
#' or used independently for comparison, export and other spectral workflows.
#'
#' @param x A Cardinal MSImagingArrays or MSImagingExperiment with completed
#'   processing. Both centroided and profile data are supported. Array binning
#'   summarizes stored observations; it does not reconstruct a profile signal.
#' @param method Summary across selected pixels: mean, sum or max.
#' @param roi Optional spatstat owin. Select acquired pixel centres inside it,
#'   respecting holes and disconnected regions.
#' @param coordinates Optional data.frame, matrix or S4Vectors DataFrame with
#'   numeric x and y columns listing exact acquired pixel centres. Repeated or
#'   unacquired pairs are errors. Additional columns are ignored.
#' @param subset Optional logical expression evaluated in Cardinal pixelData(x),
#'   with variables in the calling environment also available. Use this for
#'   existing region tags, coordinate bounds or run selection. A logical vector
#'   must have one non-missing value per pixel; scalar TRUE/FALSE is also allowed.
#' @param featureChunkSize Optional number of feature rows per block. The default
#'   uses the same byte-budget calculation as [filterPeaks()] for the selected
#'   pixels. Statistics are computed serially through Cardinal/matter.
#' @param verbose Logical; show feature-block progress.
#' @param fwhmObj FWHM model for array binning, normally from [estimateFwhm()]
#'   or [useDefaultFwhm()]. Required for arrays unless `binResolution` is supplied.
#' @param binsPerFwhm Positive number of diagnostic bins per modeled FWHM,
#'   default two (half-FWHM spacing). This is a provisional display/aggregation
#'   choice. FWHM describes peak width and does not estimate mass accuracy.
#' @param binResolution Optional positive explicit Cardinal bin resolution,
#'   in `binUnits`. If supplied, it overrides model-based resolution.
#' @param binUnits `"ppm"` (default) or `"mz"` (absolute Da). The model-derived
#'   resolution is the smallest predicted FWHM in these units divided by
#'   `binsPerFwhm`, evaluated over 1,025 equally spaced masses in `massRange`
#'   plus model knots within that range. A uniform ppm grid therefore changes
#'   its absolute bin width with mass. Binning controls apply only to arrays.
#' @param massRange Optional positive increasing pair of masses for the array
#'   diagnostic view. Defaults to the range across all selected spectra, not just
#'   the first spectrum. Restrict it for focused diagnostics. The grid starts at
#'   its lower bound and extends to the first centre at or above its upper bound
#'   so an incomplete final step cannot drop the last observations. Matching uses
#'   Cardinal's half-bin tolerance, which may include observations just outside
#'   the requested range. Results record both requested and actual grid ranges.
#'
#' @details
#' All supplied selection criteria are intersected. With no criteria, all pixels
#' are selected. An empty selection or selection spanning multiple runs is an
#' error; restrict the run using subset or native Cardinal indexing. As with
#' other spatial utilities, select a single z plane before using this function.
#'
#' For experiments, shared feature order and duplicate masses are retained.
#' For arrays, select the pixels first and call [Cardinal::bin()] with `method =
#' "sum"` to create a temporary lazy view. Each bin sums the observed intensities
#' in each selected spectrum before the requested cross-pixel statistic is taken.
#' The mean includes zero signal and divides by the full selected pixel count.
#' No normalization, peak picking or modification of the original data occurs. Selected
#' intensities must be finite and non-negative, and at least one feature must
#' exist. Complete any queued processing with Cardinal::process() beforehand.
#'
#' Only a bounded feature-by-selected-pixel block is materialized at a time.
#' Memory also includes the output spectrum and pixel-selection metadata; one
#' feature across all selected pixels is the minimum block size. Original data,
#' metadata and backing files are unchanged.
#'
#' @return A list with numeric mz and intensity vectors and a metadata list
#'   containing method, nPixels, acquisition-order pixel indices, run,
#'   centroided status, and selection criteria. No backing file is required for
#'   the returned spectrum. Array results also record `metadata$binning`, including
#'   resolution, units, mass range and the model/override source. No bins are added
#'   to an already shared-axis input. [focusPlot()] uses centroided status to choose its
#'   default stick or line display.
#'
#' @examples
#' x <- Cardinal::MSImagingExperiment(
#'     spectraData = list(intensity = matrix(c(2, 4, 0, 6, 8, 0), nrow = 2)),
#'     featureData = Cardinal::MassDataFrame(c(100, 101)),
#'     pixelData = Cardinal::PositionDataFrame(data.frame(x = 1:3, y = 1)),
#'     centroided = TRUE
#' )
#' Cardinal::pixelData(x)$region <- c("tumour", "tumour", "other")
#' spectrum <- aggregateSpectrum(x, subset = region == "tumour")
#' spectrum$intensity
#' focusPlot(spectrum, m = 100, fwhm = 0.1)
#' window <- spatstat.geom::owin(c(0.5, 2.5), c(0.5, 1.5))
#' aggregateSpectrum(x, method = "sum", roi = window)
#' aggregateSpectrum(x, method = "max", coordinates = data.frame(x = 1, y = 1))
#' # Non-unified centroided arrays: temporary bins from the fitted FWHM model.
#' example <- readExampleData()
#' aggregateSpectrum(example$msData, fwhmObj = example$fwhmObj,
#'                   massRange = c(788.5, 788.6))
#'
#' @seealso [focusPlot()], [readMsi()], [normalizeIntensity()],
#'   [Cardinal::bin()], [Cardinal::peakAlign()]
#' @md
#' @export
aggregateSpectrum <- function(x, method = c("mean", "sum", "max"), roi = NULL,
                              coordinates = NULL, subset = NULL,
                              featureChunkSize = NULL, verbose = FALSE,
                              fwhmObj = NULL, binsPerFwhm = 2, binResolution = NULL,
                              binUnits = c("ppm", "mz"), massRange = NULL) {
    .msiCheckProcessing(x)
    method <- match.arg(method)
    if (!is.logical(verbose) || length(verbose) != 1L || is.na(verbose)) {
        stop("verbose must be TRUE or FALSE.")
    }

    selection <- .spectrumPixels(x, roi, coordinates, substitute(subset), parent.frame())
    pixels <- selection$pixels
    runs <- unique(.msiRun(x)[pixels])
    if (length(runs) != 1L) {
        stop("Select a single run using subset or native Cardinal indexing before aggregating spectra.")
    }
    binning <- NULL
    originalPixels <- pixels
    if (methods::is(x, "MSImagingArrays")) {
        prepared <- .spectrumArrayBins(.msiSelectPixels(x, pixels), fwhmObj,
            binsPerFwhm, binResolution, binUnits, massRange)
        x <- prepared$data
        binning <- prepared$metadata
        pixels <- seq_along(pixels)
    }
    masses <- as.numeric(Cardinal::mz(x))
    .msiValidateMasses(masses)
    if (!length(masses)) {
        stop("At least one shared mass feature is required to aggregate spectra.")
    }

    # Size blocks from the selected pixel count, retaining file-backed storage
    # until each feature block is retrieved. Keep the original feature order.
    blocks <- .msiFeatureBlocks(x, featureChunkSize, nPixels = length(pixels))
    intensity <- numeric(length(masses))
    if (verbose) {
        progress <- utils::txtProgressBar(min = 0, max = length(blocks), style = 3)
        on.exit(close(progress), add = TRUE)
    }
    for (i in seq_along(blocks)) {
        rows <- blocks[[i]]
        block <- as.matrix(Cardinal::intensity(x)[rows, pixels, drop = FALSE])
        # Validate before summarizing: max or sum could otherwise hide invalid
        # negative observations. Zeros remain part of the mean denominator.
        .msiValidateIntensities(block)
        values <- as.numeric(Cardinal::rowStats(block,
            stat = method,
            verbose = FALSE, BPPARAM = BiocParallel::SerialParam()
        ))
        .msiValidateIntensities(values, masses[rows])
        intensity[rows] <- values
        if (verbose) {
            utils::setTxtProgressBar(progress, i)
        }
    }

    metadata <- list(
        method = method, nPixels = length(originalPixels), pixels = originalPixels,
        run = runs, centroided = ProtGenerics::centroided(x),
        selection = selection[c("roi", "coordinates", "subset")]
    )
    if (!is.null(binning)) {
        metadata$binning <- binning
    }
    list(
        mz = masses, intensity = intensity,
        metadata = metadata
    )
}

# Build a lazy binned view only for the selected array spectra. Validate original
# observations before native summation could conceal invalid intensities.
.spectrumArrayBins <- function(x, model, binsPerFwhm, resolution, units, massRange) {
    units <- match.arg(units, c("ppm", "mz"))
    if (!is.numeric(binsPerFwhm) || length(binsPerFwhm) != 1L ||
        !is.finite(binsPerFwhm) || binsPerFwhm <= 0) {
        stop("binsPerFwhm must be a positive finite number.")
    }
    if (is.null(resolution) && !inherits(model, "fwhm")) {
        stop("Array aggregation requires fwhmObj or an explicit binResolution; no instrument model is assumed.")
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
        stop("At least one observed mass is required to aggregate array spectra.")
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
                            mass.range = paddedRange, method = "sum", verbose = FALSE)
    centres <- as.numeric(Cardinal::mz(result))
    last <- which(centres >= massRange[2])[1L]
    if (is.na(last)) {
        last <- length(centres)
    }
    result <- result[seq_len(last), , drop = FALSE]
    list(data = result, metadata = list(resolution = resolution, units = units,
        binsPerFwhm = binsPerFwhm, massRange = massRange, source = source,
        gridRange = range(Cardinal::mz(result)), withinSpectrum = "sum", probes = length(probes)))
}

# Resolve all restrictions against acquisition-order pixel metadata. Coordinate
# keys use exact numeric matches before integer pairing, avoiding rounded text
# comparisons of potentially close floating-point coordinates.
.spectrumPixels <- function(x, roi, coordinates, expression, envir) {
    positions <- .msiCoordinates(x)
    keep <- rep(TRUE, nrow(positions))
    if (!is.null(roi)) {
        if (!inherits(roi, "owin")) {
            stop("roi must be a spatstat owin object.")
        }
        keep <- keep & spatstat.geom::inside.owin(positions$x, positions$y, roi)
    }
    if (!is.null(coordinates)) {
        if (is.matrix(coordinates) || methods::is(coordinates, "DataFrame")) {
            coordinates <- as.data.frame(coordinates)
        }
        if (!is.data.frame(coordinates) || !all(c("x", "y") %in% names(coordinates)) ||
            anyDuplicated(names(coordinates)) || !nrow(coordinates)) {
            stop("coordinates must be a non-empty table with numeric x and y columns.")
        }
        coordinates <- coordinates[, c("x", "y"), drop = FALSE]
        if (!all(vapply(coordinates, is.numeric, logical(1))) ||
            any(!is.finite(as.matrix(coordinates)))) {
            stop("coordinates must contain finite numeric x and y values.")
        }
        keys <- paste(match(positions$x, positions$x), match(positions$y, positions$y), sep = ":")
        requested <- paste(match(coordinates$x, positions$x), match(coordinates$y, positions$y), sep = ":")
        if (any(!requested %in% keys)) {
            stop("coordinates must list exact acquired pixel centres.")
        }
        if (anyDuplicated(requested)) {
            stop("coordinates must not contain repeated x/y pairs.")
        }
        keep <- keep & keys %in% requested
    }

    # Evaluate user expressions as Cardinal does: metadata names take precedence
    # over the caller's variables, which remain available for thresholds/labels.
    predicate <- eval(expression, envir = as.data.frame(Cardinal::pixelData(x)), enclos = envir)
    if (!is.null(predicate)) {
        if (!is.logical(predicate) || anyNA(predicate) ||
            !length(predicate) %in% c(1L, length(keep))) {
            stop("subset must evaluate to non-missing logical values: one per pixel or a single TRUE/FALSE.")
        }
        keep <- keep & predicate
    }
    pixels <- which(keep)
    if (!length(pixels)) {
        stop("No acquired pixels satisfy the spectrum selection.")
    }
    list(
        pixels = pixels, roi = roi, coordinates = coordinates,
        subset = if (is.null(expression)) NULL else paste(deparse(expression), collapse = " ")
    )
}
