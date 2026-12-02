#' fwhm Class Constructor
#'
#' This constructs a 'fwhm' object which stores information about the calculated full width half maximum.
#' Use this constructor with a custom interpolator or [estimateFwhm()].
#'
#' @param fwhmInterpolator A function that is used to find fwhm value for any given m/z.
#' @param  peaks  The m/z values of the peaks of a single spectrum.
#' @param  fwhmVals   The corresponding fwhm values in Da.
#'
#' @return
#' An S3 object 'fwhm' with the following entries \cr
#' \itemize{
#'   \item fwhmInterpolator: A function that is used to find fwhm value for any given m/z.
#'   \item peaks: The m/z values of the peaks of a single spectrum that were used for fwhm calculation.
#'   \item fwhmVals: The corresponding fwhm values in Da.
#' }
#'
#' @export
#'

fwhm <- function(fwhmInterpolator, peaks = NA_real_, fwhmVals = NA_real_) {
    # definition
    obj <- list(fwhmInterpolator = fwhmInterpolator, peaks = peaks, fwhmVals = fwhmVals)

    # integrity checks
    if (length(obj$peaks) != length(obj$fwhmVals)) {
        stop("lengths of peaks and fwhmVals slots have to be equal. \n")
    }

    if (class(obj$fwhmInterpolator) != "function") {
        stop("provided fwhmInterpolator slot is not a function. \n")
    }

    class(obj) <- "fwhm"

    return(obj)
}

#' @export
print.fwhm <- function(x, ...) {
    obj <- x

    cat("S3 object 'fwhm' holding fwhm data of a certain mass spectrum. \n ")
    cat("fwhm data is based on ", length(obj$peaks), "fwhm values,.\n")
}

#' @export
plot.fwhm <- function(x, ...) {
    obj <- x

    r <- range(obj$peaks)
    qp <- seq(r[1], r[2])
    plot(
        x = obj$peaks, y = obj$fwhmVals,
        main = "Estimated fwhm(m/z)", xlab = "m/z (Da)", ylab = "fwhm", ...
    )
    lines(x = qp, y = getFwhm(obj, qp), col = "green", lwd = 2)
}
