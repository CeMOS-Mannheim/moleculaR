#' Plot a spectrum around target masses
#'
#' Display one Cardinal spectrum and its FWHM-based Gaussian search windows.
#' Numeric mz/intensity lists, including [readSingleSpect()] and
#' [aggregateSpectrum()] output, also work. Optionally aggregate an ROI directly.
#' @param x A Cardinal MSI object or numeric mz/intensity list/data frame.
#' @param m Positive target mass vector.
#' @param fwhm Positive widths paired with m, usually from [getFwhm()]. If NULL,
#'   derive them from `fwhmObj`. Supply either widths or a model.
#' @param sigmalim Positive number of standard deviations defining the focus.
#'   Gaussian overlays span three standard deviations on either side.
#' @param col Optional colors paired with the target masses.
#' @param pixel Spectrum index in acquisition order. Defaults to the first.
#' @param type Optional base graphics type; default h for centroided Cardinal
#'   spectra (including aggregates with centroid metadata) and l otherwise.
#' @param roi,coordinates,subset Optional [aggregateSpectrum()] pixel restrictions.
#'   Supplying a restriction requests aggregation of the selected spectra.
#'   These arguments are named-only and cannot be combined with pixel.
#' @param method Optional aggregation method: mean, sum or max. Explicitly
#'   supplying method requests aggregation even without a pixel restriction.
#' @param featureChunkSize Optional feature rows per aggregate block; see
#'   [aggregateSpectrum()]. These options leave single-pixel plotting unchanged.
#' @param ... Additional arguments to graphics::plot(), such as main or lwd.
#'
#' @details
#' With no aggregation options, plot the spectrum selected by pixel, retaining
#' support for both Cardinal MSI representations. Supply roi, coordinates or
#' subset to plot a mean spectrum over the matching
#' pixels. Selection criteria are intersected. Use subset for Cardinal pixelData
#' tags, such as `subset = region == "tumour"`, or coordinate bounds.
#'
#' Explicit `method = "mean"`, `"sum"` or `"max"` also requests aggregation,
#' using all pixels when no restriction is supplied. MSImagingArrays are binned
#' temporarily using the FWHM model or supplied target widths; shared-axis
#' experiments retain their features. Do not
#' combine pixel with aggregation options. Empty selections, multiple selected
#' runs and queued processing follow the errors documented in [aggregateSpectrum()].
#'
#' To reuse or inspect the summary, call [aggregateSpectrum()] first and pass
#' its mz/intensity output to this function. Direct ROI plotting delegates to
#' that same utility; it applies the same statistics, validation and zero-signal
#' policy. Both workflows retain aggregation metadata in the returned plot data.
#' An explicit type always overrides the default inferred from centroid status.
#'
#' @return Invisibly, the plotted numeric spectrum and sorted target/width/color
#'   table. Aggregate metadata are included when present. Without aggregation,
#'   only one spectrum is retrieved. The original object is not changed.
#' @param fwhmObj Optional FWHM model, also used to choose array diagnostic bin
#'   resolution. If only target widths are given, array aggregation uses a local
#'   linear interpolation of those widths (constant beyond the supplied targets).
#' @param binsPerFwhm,binResolution,binUnits,massRange Array binning controls passed
#'   to [aggregateSpectrum()]. Defaults are two bins per FWHM, with model-derived
#'   ppm resolution. The default array `massRange` is the displayed Gaussian focus
#'   range, avoiding a full-acquisition bin grid for a zoomed plot. Supplying these
#'   controls explicitly requests aggregation; supplying only a model does not.
#' @examples
#' example <- readExampleData()
#' focusPlot(example$msData, 788.5447, getFwhm(example$fwhmObj, 788.5447))
#' # Aggregate the original arrays using temporary FWHM-based diagnostic bins.
#' focusPlot(example$msData, 788.5447, fwhmObj = example$fwhmObj, method = "mean")
#'
#' # A shared-axis experiment with reusable Cardinal region tags.
#' x <- Cardinal::MSImagingExperiment(
#'     spectraData = list(intensity = matrix(c(2, 4, 0, 6, 8, 0), nrow = 2)),
#'     featureData = Cardinal::MassDataFrame(c(100, 101)),
#'     pixelData = Cardinal::PositionDataFrame(data.frame(x = 1:3, y = 1)),
#'     centroided = TRUE
#' )
#' Cardinal::pixelData(x)$region <- c("tumour", "tumour", "other")
#' # Two-step workflow: retain the spectrum for other analyses.
#' spectrum <- aggregateSpectrum(x, subset = region == "tumour", method = "mean")
#' focusPlot(spectrum, m = 100, fwhm = 0.1)
#' # The same mean spectrum can be plotted directly.
#' focusPlot(x, m = 100, fwhm = 0.1, subset = region == "tumour")
#' # Coordinate bounds and another aggregation method.
#' focusPlot(x, m = 100, fwhm = 0.1, subset = x <= 2, method = "max")
#'
#' @seealso [aggregateSpectrum()] for selection, statistics and returned metadata;
#'   [readSingleSpect()] for individual numeric profiles.
#' @md
#' @export
focusPlot <- function(x, m, fwhm = NULL, sigmalim = 6, col = NULL, pixel = 1L,
                      type = NULL, ..., roi = NULL, coordinates = NULL,
                      subset = NULL, method = c("mean", "sum", "max"),
                      featureChunkSize = NULL, fwhmObj = NULL,
                      binsPerFwhm = 2, binResolution = NULL,
                      binUnits = c("ppm", "mz"), massRange = NULL) {
    if (is.null(fwhm)) {
        if (is.null(fwhmObj)) {
            stop("Supply fwhm widths or fwhmObj.")
        }
        fwhm <- getFwhm(fwhmObj, m)
    }
    queries <- .msiBatchQueries(m, fwhm, "Gaussian")
    if (!length(m)) {
        stop("Supply at least one target mass.")
    }
    if (!is.numeric(sigmalim) || length(sigmalim) != 1L ||
        !is.finite(sigmalim) || sigmalim <= 0) {
        stop("sigmalim must be positive and finite.")
    }
    if (is.null(col)) {
        col <- grDevices::rainbow(length(m))
    }
    if (length(col) != length(m) || anyNA(col)) {
        stop("col must have one color per target.")
    }
    grDevices::col2rgb(col)

    aggregate <- !is.null(roi) || !is.null(coordinates) || !missing(subset) ||
        !missing(method) || !is.null(featureChunkSize) || !missing(binsPerFwhm) ||
        !is.null(binResolution) || !missing(binUnits) || !is.null(massRange)
    if (aggregate) {
        if (!missing(pixel)) {
            stop("Choose either pixel or spectrum aggregation options, not both.")
        }
        if (methods::is(x, "MSImagingArrays")) {
            if (is.null(massRange)) {
                sigma <- queries$fwhm / (2 * sqrt(2 * log(2)))
                massRange <- range(queries$mz - sigmalim * sigma, queries$mz + sigmalim * sigma)
                massRange[1] <- max(.Machine$double.eps, massRange[1])
            }
            if (is.null(fwhmObj) && is.null(binResolution)) {
                if (length(unique(queries$mz)) == 1L) {
                    width <- min(queries$fwhm)
                    interpolation <- function(mz) rep(width, length(mz))
                } else {
                    interpolation <- stats::approxfun(queries$mz, queries$fwhm, rule = 2, ties = min)
                }
                fwhmObj <- moleculaR::fwhm(interpolation)
            }
        }
        # Preserve the unevaluated metadata expression and the caller's scope.
        # The public utility owns both selection and the spectral calculation.
        x <- do.call(aggregateSpectrum, list(
            x = x, method = method, roi = roi, coordinates = coordinates,
            subset = substitute(subset), featureChunkSize = featureChunkSize,
            fwhmObj = fwhmObj, binsPerFwhm = binsPerFwhm,
            binResolution = binResolution, binUnits = binUnits, massRange = massRange
        ), envir = parent.frame())
    }
    metadata <- if (is.list(x) && is.list(x$metadata)) x$metadata else NULL
    if (.msiIsObject(x)) {
        .msiCheckProcessing(x)
        if (!is.numeric(pixel) || length(pixel) != 1L || !is.finite(pixel) ||
            pixel != floor(pixel) || pixel < 1 || pixel > .msiNumberOfPixels(x)) {
            stop("pixel must select one acquired spectrum.")
        }
        if (is.null(type)) {
            type <- if (isTRUE(ProtGenerics::centroided(x))) {
                "h"
            } else {
                "l"
            }
        }
        spectrum <- .msiSpectrumVectors(x, pixel)
    } else {
        if (!is.list(x) || !all(c("mz", "intensity") %in% names(x))) {
            stop("x must be a Cardinal MSI object or a numeric mz/intensity spectrum.")
        }
        spectrum <- list(mz = x$mz, intensity = x$intensity)
        if (is.null(type)) {
            type <- if (isTRUE(metadata$centroided)) "h" else "l"
        }
    }
    .msiValidateMasses(spectrum$mz)
    .msiValidateIntensities(spectrum$intensity, spectrum$mz)
    ordering <- order(m)
    targets <- data.frame(m = m[ordering], fwhm = fwhm[ordering], col = col[ordering])
    sigma <- targets$fwhm / (2 * sqrt(2 * log(2)))
    xrange <- range(targets$m - sigmalim * sigma, targets$m + sigmalim * sigma)
    keep <- spectrum$mz >= xrange[1] & spectrum$mz <= xrange[2]
    if (!any(keep)) {
        warning("No measured observations in the focus range; consider increasing sigmalim.")
    }
    mz <- spectrum$mz[keep]
    intensity <- spectrum$intensity[keep]
    sortSpectrum <- order(mz)
    mz <- mz[sortSpectrum]
    intensity <- intensity[sortSpectrum]
    ymax <- if (length(intensity)) {
        max(intensity)
    } else {
        0
    }
    if (ymax <= 0) {
        ymax <- 1
    }
    old <- graphics::par(mar = c(5, 5, 4, 5))
    on.exit(graphics::par(old), add = TRUE)
    arguments <- utils::modifyList(list(
        x = mz, y = intensity, type = type,
        xlim = xrange, ylim = c(0, ymax), xlab = "m/z (Da)", ylab = "Intensity",
        main = "Spectrum and Gaussian search windows"
    ), list(...))
    do.call(graphics::plot, arguments)
    for (i in seq_len(nrow(targets))) {
        grid <- seq(targets$m[i] - 3 * sigma[i], targets$m[i] + 3 * sigma[i], length.out = 201L)
        weights <- gaussWeight(grid, targets$m[i], targets$fwhm[i])
        graphics::polygon(c(grid[1], grid, tail(grid, 1)), c(0, weights * ymax, 0),
            col = grDevices::adjustcolor(targets$col[i], alpha.f = 0.2), border = NA
        )
        graphics::abline(v = targets$m[i], col = targets$col[i], lty = "dashed")
    }
    graphics::axis(4, at = pretty(c(0, ymax)), labels = signif(pretty(c(0, ymax)) / ymax, 3))
    graphics::mtext("Gaussian weight", side = 4, line = 3)
    result <- list(mz = mz, intensity = intensity, targets = targets)
    if (!is.null(metadata)) {
        result$metadata <- metadata
    }
    invisible(result)
}
