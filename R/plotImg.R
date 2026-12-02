#' Plot raster images of type `im`
#'
#' A method to plot `im` objects of the `spatstat` package. This calls `plot.im` with
#' pre-defined defaults. For more control over the plotting please use `plot.im`.
#'
#' @param obj S3 object of type `im`.
#' @param colourPal the colourmap to be used, see `?viridis::viridis_pal`.
#' @param uniformCol a character specifying a single colour. This will override `colourPal`.
#' @param rescale logical, whether to scale the intensities of the output plot
#' to (0,1] interval.
#' @param smooth logical, whether to apply image smoothing via an isotropic
#' Gaussian kernel.
#' @param transpFactor Transparency fraction. Numerical value or vector of values between 0 and 1,
#' giving the opaqueness of a colour. A fully opaque colour has `transpFactor=1`.
#' @param irange a numeric of length 2, a custome intensity range for plotting. Incompatible with `rescale`;
#' if provided, `rescale` will be set to `FALSE`.
#' @param ribargs a list of additional arguments to control the display of the ribbon. see
#' `?spatstat.geom::plot.im` for details.
#' @param ribsep a numeric controlling the space between the ribbon and the image.
#' @param ... further arguments passed to `plot.im`.
#'
#' @return nothing, plots only.
#'
#' @export
#'
#'
plotImg <- function(obj, colourPal = "inferno", uniformCol = NULL,
                    rescale = TRUE, smooth = FALSE, transpFactor = 1,
                    irange = NULL, ribargs = list(las = 2, cex.axis = 1.25),
                    ribsep = 0.05, ...) {
    if (class(obj) != "im") {
        stop("provided obj must be of type 'im'.\n")
    }

    # msi uses reversed y axis
    imageArgs <- list(...)

    if ("ylim" %in% names(imageArgs)) {
        yrange <- rev(imageArgs[["ylim"]])
    } else {
        yrange <- rev(obj$yrange)
    }

    if (is.null(uniformCol)) {
        if (smooth) {
            obj <- spatstat.explore::Smooth.im(obj,
                sigma = 0.5,
                bleed = FALSE, normalise = TRUE
            )
        }

        if (rescale & is.null(irange)) {
            obj <- .rescale(obj)
        }

        if (is.null(irange)) {
            irange <- range(obj$v, na.rm = T)
        }

        spatstat.geom::plot.im(
            x = obj,
            col = spatstat.geom::colourmap(spatstat.geom::to.transparent((viridis::viridis_pal(option = colourPal)(100)), transpFactor),
                range = irange
            ),
            ylim = yrange,
            box = FALSE,
            ribargs = ribargs,
            ribsep = ribsep,
            ...
        )
    } else {
        col <- spatstat.geom::to.transparent(uniformCol, transpFactor)

        spatstat.geom::plot.im(
            x = obj,
            col = col,
            ylim = yrange,
            box = FALSE,
            ribargs = ribargs,
            ribsep = ribsep,
            ...
        )
    }
}
