#' Create a Hotspot Window for Simulation
#'
#'
#'
#' @param shape centralCircle, multiCircle, or donut.
#' @param radius One radius, five radii for multiCircle, or inner/outer donut radii.
#' @param backgroundLength Side length of the square containing the hotspot.
#' @return A spatstat owin describing the hotspot geometry.
#'
#' @export
#'
createHotspotWin <- function(shape = "centralCircle", radius = 25, backgroundLength = 100) {
    hotspotwin <- switch(shape,
        "centralCircle" = {
            if (length(radius) > 1) {
                stop("for shape 'centralCircle' the radius must have 1 value. \n")
            }

            spatstat.geom::disc(radius = radius, centre = c(backgroundLength / 2, backgroundLength / 2))
        },
        "multiCircle" = {
            if (length(radius) != 5 & length(radius) != 1) {
                stop("for shape 'multiCircle' the radius must have either 1 or 5 values. \n")
            }

            if (length(radius) == 1) {
                radius <- rep(radius, 5)
            }

            centers <- data.frame(
                x = c(
                    backgroundLength / 4,
                    backgroundLength / 4 * 2,
                    backgroundLength / 4 * 3,
                    backgroundLength / 4 * 3,
                    backgroundLength / 4
                ),
                y = c(
                    backgroundLength / 4,
                    backgroundLength / 4 * 2,
                    backgroundLength / 4 * 3,
                    backgroundLength / 4,
                    backgroundLength / 4 * 3
                )
            )

            winlist <- lapply(seq(1, length(radius)), FUN = function(i) {
                spatstat.geom::disc(radius = radius[i], centre = centers[i, ])
            })

            do.call(spatstat.geom::union.owin, winlist)
        },
        "donut" = {
            if (length(radius) != 2) {
                stop("for shape 'donut' the radius must have either 2 values. \n")
            }

            if (diff(radius) == 0) {
                stop("for shape 'donut' the radius must have either 2 not equal values. \n")
            }

            radius <- sort(radius, decreasing = TRUE)

            winlist <- lapply(radius, FUN = function(i) {
                spatstat.geom::disc(radius = i, centre = c(backgroundLength / 2, backgroundLength / 2))
            })

            names(winlist) <- c("A", "B")

            do.call(spatstat.geom::setminus.owin, winlist)
        },
        stop("shape must be one of c('centralCircle', 'multiCircle', 'donut'). \n")
    )

    return(hotspotwin)
}
