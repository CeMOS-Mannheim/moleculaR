#' Plot analytePointPattern
#'
#' A method to plot `analytePointPattern` objects. This calls `plot.ppp` with
#' pre-defined defaults. For more control over the plotting please use `plot.ppp`.
#'
#' @param obj S3 object of type `analytePointPattern` (and `spp`).
#' @param colourPal Palette name passed to \code{viridis::viridis_pal}.
#'   Defaults to \code{"viridis"}; use \code{"inferno"} for the previous palette.
#' @param uniformCol a character specifying a single colour. This will override `colourPal`.
#' @param transpFactor Transparency fraction. Numerical value or vector of values between 0 and 1,
#' giving the opaqueness of a colour. A fully opaque colour has `transpFactor=1`.
#' @param rescale logical, whether to scale the intensities of the output plot
#' to the existing (0,10] display interval.
#' @param pch     a positive integer, or a single character. See `?par`.
#' @param size    the size of the symbol: a positive number or zero. see`?symbolmap`.
#' @param main  character, title of the plot. If not given, the m/z value of `obj` is used.
#' @param leg.side position of legend relative to main plot.
#' @param leg.args list of additional arguments passed to control the legend. see
#' `?spatstat.geom::plot.ppp` for more details.
#' @param ... further arguments passed to `spatstat.geom::plot.ppp`.
#'
#' @return nothing, plots only.
#'
#' @export
#'
plotAnalyte <- function(obj, colourPal = "viridis", uniformCol = NULL, transpFactor = 1,
                        rescale = TRUE, pch = 19, size = 0.4, main = NULL,
                        leg.side = "right", leg.args = list(cex = 3, cex.axis = 1.25), ...) {
    if (!("analytePointPattern" %in% class(obj))) {
        stop("provided obj is not of type 'analytePointPattern'. \n")
    }

    if (obj$n > 30000) {
        cat("plotting ", format(obj$n, big.mark = ","), " points - this takes time! \n")
    }

    if (is.null(main)) {
        if (length(obj$metaData$mzVals) > 1) {
            main <- paste0("Collective SPP of ", length(obj$metaData$mzVals), " m/z Values")
        } else {
            mz <- ifelse(is.numeric(obj$metaData$mzVals),
                as.character(round(obj$metaData$mzVals, 4)),
                obj$metaData$mzVals
            ) # to account for simulation cases

            main <- paste0("m/z ", mz)
        }
    }

    # msi uses reversed y axis
    args <- list(...)

    if ("ylim" %in% names(args)) {
        yrange <- rev(args[["ylim"]])
    } else {
        yrange <- rev(obj$window$yrange)
    }

    if (obj$n == 0) {
        spatstat.geom::plot.ppp(obj,
            use.marks = TRUE, which.marks = "intensity",
            ylim = yrange,
            main = main
        )
    } else {
        if (is.null(uniformCol)) {
            if (rescale) {
                obj <- .rescale(obj)
            }

            colfun <- spatstat.geom::colourmap(
                col = spatstat.geom::to.transparent((viridis::viridis_pal(option = colourPal)(100)), transpFactor),
                range = range(obj$marks$intensity)
            )

            spatstat.geom::plot.ppp(obj,
                use.marks = TRUE, which.marks = "intensity",
                ylim = yrange,
                main = main,
                symap = spatstat.geom::symbolmap(
                    pch = pch,
                    cols = colfun,
                    size = size,
                    range = range(obj$marks$intensity)
                ),
                leg.side = leg.side,
                leg.args = leg.args,
                ...
            ) # colors according to intensity
        } else {
            if (rescale) {
                obj <- .rescale(obj)
            }

            col <- spatstat.geom::to.transparent(uniformCol, transpFactor)

            spatstat.geom::plot.ppp(obj,
                use.marks = TRUE, which.marks = "intensity",
                ylim = yrange,
                main = main,
                symap = spatstat.geom::symbolmap(
                    pch = pch,
                    cols = col,
                    size = size
                ),
                leg.side = leg.side,
                leg.args = leg.args,
                ...
            )
        }
    }
}
