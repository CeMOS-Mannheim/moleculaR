#' Get fwhm for a given m/z value
#'
#' This is a method for S3 class `fwhm` to interpolate fwhm values.
#'
#' @param obj S3 object of type `fwhm`.
#' @param mzVals m/z value (Da) at which to estimate the fwhm.
#'
#' @return returns a numeric, estimated fwhm at the given m/z.
#'
#' @export
getFwhm <- function(obj, mzVals) {
    if (class(obj) != "fwhm") {
        stop("obj must be an S3 object of type 'fwhm'\n")
    }

    obj$fwhmInterpolator(mzVals)
}
