#' Aggregate spectra over a region of interest
#'
#' Compute a mean, sum or maximum spectrum from selected acquired pixels of a
#' shared-axis Cardinal experiment. The result can be passed to [focusPlot()]
#' or used independently for comparison, export and other spectral workflows.
#'
#' @param x A Cardinal MSImagingExperiment with completed processing. Both
#'   centroided and profile data are supported. MSImagingArrays must first be
#'   binned/aligned with Cardinal to produce an MSImagingExperiment.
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
#'
#' @details
#' All supplied selection criteria are intersected. With no criteria, all pixels
#' are selected. An empty selection or selection spanning multiple runs is an
#' error; restrict the run using subset or native Cardinal indexing. As with
#' other spatial utilities, select a single z plane before using this function.
#'
#' The shared feature order and duplicate masses are retained. The mean includes
#' zero signal and divides by the full selected pixel count. No normalization,
#' mass matching, binning, interpolation or peak picking is performed. Selected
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
#'   the returned spectrum. [focusPlot()] uses centroided status to choose its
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
#'
#' @seealso [focusPlot()], [readMsi()], [normalizeIntensity()],
#'   [Cardinal::bin()], [Cardinal::peakAlign()]
#' @md
#' @export
aggregateSpectrum <- function(x, method = c("mean", "sum", "max"), roi = NULL,
                              coordinates = NULL, subset = NULL,
                              featureChunkSize = NULL, verbose = FALSE) {
    if (!methods::is(x, "MSImagingExperiment")) {
        stop("aggregateSpectrum requires an MSImagingExperiment. Bin/align MSImagingArrays with Cardinal to produce a shared-axis MSImagingExperiment first.")
    }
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

    list(
        mz = masses, intensity = intensity,
        metadata = list(
            method = method, nPixels = length(pixels), pixels = pixels,
            run = runs, centroided = ProtGenerics::centroided(x),
            selection = selection[c("roi", "coordinates", "subset")]
        )
    )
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
