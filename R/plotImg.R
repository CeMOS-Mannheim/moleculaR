#' Plot raster images of type `im`
#'
#' A method to plot `im` objects of the `spatstat` package. This calls `plot.im` with
#' pre-defined defaults. For more control over the plotting please use `plot.im`.
#'
#' @param obj S3 object of type `im`.
#' @param colourPal Palette name passed to \code{viridis::viridis_pal}.
#'   Defaults to \code{"viridis"}; use \code{"inferno"} for the previous palette.
#' @param uniformCol a character specifying a single colour. This will override `colourPal`.
#' @param rescale logical, whether to scale the intensities of the output plot
#' to the existing (0,10] display interval.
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
#'   Image titles are drawn in the top plot margin so they remain outside the
#'   tissue when the MSI y axis is reversed. Title styling arguments are retained.
#'
#' @return Invisibly, the colour map returned by `spatstat.geom::plot.im`.
#'   The image is drawn unless `do.plot = FALSE` is supplied through `...`.
#'
#' @export
#'
#'
plotImg <- function(obj, colourPal = "viridis", uniformCol = NULL,
                    rescale = TRUE, smooth = FALSE, transpFactor = 1,
                    irange = NULL, ribargs = list(las = 2, cex.axis = 1.25),
                    ribsep = 0.05, ...) {
    if (class(obj) != "im") {
        stop("provided obj must be of type 'im'.\n")
    }

    # MSI uses a reversed y axis. Keep the title outside those data coordinates:
    # plot.im's window title can overlap tissue on wide, disconnected images.
    imageArgs <- list(...)
    main <- if ("main" %in% names(imageArgs)) imageArgs$main else "obj"
    yrange <- if ("ylim" %in% names(imageArgs)) rev(imageArgs$ylim) else rev(obj$yrange)
    drawTitle <- !isTRUE(imageArgs$add) && !identical(imageArgs$do.plot, FALSE) &&
        !identical(imageArgs$ann, FALSE) && !identical(imageArgs$show.all, FALSE)
    titleStyle <- imageArgs[intersect(names(imageArgs), c("cex.main", "col.main", "font.main", "adj"))]
    imageArgs[c("main", "ylim")] <- NULL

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
            irange <- range(obj$v, na.rm = TRUE)
        }

        col <- spatstat.geom::colourmap(
            spatstat.geom::to.transparent(viridis::viridis_pal(option = colourPal)(100), transpFactor),
            range = irange
        )
    } else {
        col <- spatstat.geom::to.transparent(uniformCol, transpFactor)
    }

    plotted <- do.call(spatstat.geom::plot.im, c(list(
        x = obj, col = col, ylim = yrange, box = FALSE,
        ribargs = ribargs, ribsep = ribsep, main = ""
    ), imageArgs))
    if (drawTitle && !is.null(main)) {
        do.call(graphics::title, c(list(main = main), titleStyle))
    }
    invisible(plotted)
}
