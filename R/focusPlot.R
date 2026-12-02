#' Plot a spectrum around target masses
#'
#' Display one Cardinal spectrum and its FWHM-based Gaussian search windows.
#' Numeric mz/intensity lists, including [readSingleSpect()] output, also work.
#' @param x A Cardinal MSI object or numeric mz/intensity list/data frame.
#' @param m Positive target mass vector.
#' @param fwhm Positive widths paired with m, usually from [getFwhm()].
#' @param sigmalim Positive number of standard deviations defining the focus.
#'   Gaussian overlays span three standard deviations on either side.
#' @param col Optional colors paired with the target masses.
#' @param pixel Spectrum index in acquisition order. Defaults to the first.
#' @param type Optional base graphics type; default h for centroided Cardinal
#'   spectra and l for profiles or numeric input.
#' @param ... Additional arguments to graphics::plot(), such as main or lwd.
#' @return Invisibly, the plotted numeric spectrum and sorted target/width/color
#'   table. Only one spectrum is retrieved; the original object is not changed.
#' @examples
#' example <- readExampleData()
#' focusPlot(example$msData, 788.5447, getFwhm(example$fwhmObj, 788.5447))
#' @export
focusPlot <- function(x, m, fwhm, sigmalim = 6, col = NULL, pixel = 1L,
                      type = NULL, ...) {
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
            type <- "l"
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
    invisible(list(mz = mz, intensity = intensity, targets = targets))
}
