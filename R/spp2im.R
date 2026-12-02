#' Convert `analytePointPattern` to `im`
#'
#' A method to convert `analytePointPattern` objects to `im` objects.
#'
#' @param obj S3 object of type `analytePointPattern` (and `spp`).
#' @param weighted a logical, whether to scale points by their intensities.
#' @param rescale logical, whether to scale the intensities of the output `im` object
#' to [0,1] interval.
#' @param zero.rm for internal use only.
#' @param ... additional arguments passed to `spatstat.geom::pixellate`.
#'
#' @return an object of type `im` (see `spatstat` documentation).
#'
#' @export
#'

spp2im <- function(obj, weighted = TRUE, rescale = FALSE, zero.rm = FALSE, ...) {
    if (!("analytePointPattern" %in% class(obj))) {
        stop("provided obj is not of type 'analytePointPattern'. \n")
    }

    win <- obj$window

    if (weighted) {
        w <- obj$marks$intensity
    } else {
        w <- NULL
    }

    im <- spatstat.geom::pixellate(obj,
        weights = w,
        W = spatstat.geom::as.mask(win, dimyx = c(diff(win$yrange), diff(win$xrange))),
        ...
    )

    im <- spatstat.geom::as.im(im) # fix coordinates inconsistencies

    if (zero.rm) {
        im[im == 0] <- NA
    }

    if (rescale) {
        im <- .rescale(im)
    }

    return(im)
}
