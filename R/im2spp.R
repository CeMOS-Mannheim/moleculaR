#' Convert `im` to `analytePointPattern`
#'
#' A method to convert `im` objects to `analytePointPattern` objects.
#'
#' @param obj S3 object of type `im`.
#' @param win S3 object of type `owin` representing the window or the resulting
#' `analytePointPattern` object.
#' @param rescale logical, whether to scale the intensities of the output `im` object
#' to [0,1] interval.
#' @param zero.rm for internal use only.
#' @param mzVal optional, the m/z value of the analyte represnted in `obj`.
#'
#' @return an object of type `analytePointPattern`.
#'
#' @export
#'

im2spp <- function(obj, win, rescale = FALSE, zero.rm = TRUE, mzVal = "mz") {
    if (!(class(obj) == "im")) {
        stop("provided obj is not of type 'im'. \n")
    }

    # remove zeroes which might be a result of ceorcing from ppp to im
    if (zero.rm) {
        obj[obj == 0] <- NA
    }

    obj <- spatstat.geom::as.im(obj) # fix coordinates inconsistencies

    if (rescale) {
        obj <- .rescale(obj)
    }

    # convert back to dataframe
    imdf <- spatstat.geom::as.data.frame.im(x = obj)

    if (any(is.infinite(imdf$value))) {
        imdf <- imdf[which(is.finite(imdf$value)), ]
    }

    sppObj <- analytePointPattern(
        x = imdf$x, y = imdf$y,
        intensity = imdf$value,
        win = win, mzVals = "expr"
    )

    return(sppObj)
}
