#' Dice Similarity Coefficient of two window objects
#'
#' This function Calculates the Dice similarity coefficient of two
#' window objects of type `owin` (see `?spatstat.geom::owin`).
#'
#' @param win0    a reference image object of type `owin`.
#' @param win1    a second image object of type `owin`.
#' @param winBackground an optional bounding window of type `owin` which acts as
#' the background window for both `win0` and `win1`. This is only used for
#' visualization.
#' @param plot   whether to plot the result.
#' @return
#' A numeric, the calculated Dice similarity coefficient.
#'
#' @export
#'
dsc <- function(win0, win1, winBackground = NULL, plot = FALSE) {
    stopifnot(class(win0) == "owin", class(win1) == "owin")

    s <- spatstat.geom::intersect.owin(win0, win1)

    if (is.null(s)) {
        warning("No intersection of win0 and win1, zero DSC is returned.\n")

        return(0)
    }

    dscVal <- (2 * spatstat.geom::area.owin(s)) / (spatstat.geom::area.owin(win0) + spatstat.geom::area.owin(win1))

    if (plot) {
        if (!is.null(winBackground)) {
            spatstat.geom::plot.owin(winBackground,
                ylim = rev(winBackground$yrange),
                main = paste0("Dice Similarity Coefficient = ", round(dscVal, 3))
            )
            spatstat.geom::plot.owin(win0, col = rgb(0, 1, 0, 1), add = TRUE)
            spatstat.geom::plot.owin(win1, col = rgb(1, 0, 0, 1), add = TRUE)
            spatstat.geom::plot.owin(s, col = rgb(1, 1, 0, 1), add = TRUE)
        } else {
            spatstat.geom::plot.owin(win0,
                ylim = rev(win0$yrange),
                col = rgb(0, 1, 0, 1),
                main = paste0("Dice Similarity Coefficient = ", round(dscVal, 3))
            )
            spatstat.geom::plot.owin(win1, col = rgb(1, 0, 0, 1), add = TRUE)
            spatstat.geom::plot.owin(s, col = rgb(1, 1, 0, 1), add = TRUE)
        }

        legend("topleft",
            bty = "n", horiz = FALSE,
            legend = c("win0", "win1", "intersection"),
            col = c(rgb(0, 1, 0, 1), rgb(1, 0, 0, 1), rgb(1, 1, 0, 1)),
            pch = 15, cex = 1
        )
    }

    return(dscVal)
}
