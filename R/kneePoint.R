#' Find Knee (or elbow) point of a curve
#'
#' This function calculates the knee/elbow point of a curve based on the kneedle
#' algorithm (Satopaa et al., 2011). This simplified implementation is used by
#' \code{\link{.bw.spAutoCorr}} and can also analyze other numeric curves.
#'
#' @param x 	   x values representing the bandwidth values
#' @param y         y values representing the Moran's I statistic.
#' @param df        degrees of freedom for the smoothing spline.
#' @param plot   whether to plot the result.
#' @param xQuery    x values to be used for smoothing the original curve via
#' a fitted spline.
#' @param sign +1 for increasing values (knee) and  -1 for decreasing values (elbow).
#' @param ... arguments passed to `plot`.
#'
#' @return
#' Returns a numeric, the calculated knee point representing the optimum bandwidth.
#'
#' @export
#' @keywords spatial
#'
#' @references
#' Satopaa, Ville, et al. "Finding a" kneedle" in a haystack: Detecting knee points
#' in system behavior." 2011 31st international conference on distributed computing
#' systems workshops. IEEE, 2011. (doi: 10.1109/ICDCSW.2011.20)
#'

kneePoint <- function(x, y, df = 7,
                      xQuery = seq(range(x)[1], range(x)[2], 0.1),
                      plot = FALSE, sign = +1, ...) {
    # fit a smoothing spline/loess
    smoothx <- xQuery
    smoothspl <- smooth.spline(x = x, y = y, df = df)
    smoothy <- predict(smoothspl, x = smoothx)$y

    # normalize points of the smoothing curve to unit square
    smoothnx <- (smoothx - min(smoothx)) / (max(smoothx) - min(smoothx))
    smoothny <- (smoothy - min(smoothy)) / (max(smoothy) - min(smoothy))

    # apply kneedle
    k <- .kneedle(x = smoothnx, y = smoothny, sign = sign)

    if (plot) {
        par(mar = c(5.1, 5.1, 4.1, 2.1))
        plot(
            x = smoothx, y = smoothy, type = "l",
            main = "Knee-point estimation",
            xlab = "Gaussian Bandwidth",
            ylab = "Moran's I",
            ...
        )

        # defaults
        lwd <- 1
        cex <- 1

        # extract size arg from ...
        pargs <- list(...)

        if (length(pargs) > 0) {
            n <- names(pargs)

            if ("lwd" %in% n) {
                lwd <- pargs$lwd
            }

            if ("cex.lab" %in% n) {
                cex <- pargs$cex.lab
            }
        }

        abline(v = smoothx[k], col = "chocolate1", lty = "dashed", lwd = lwd)

        legend("right",
            bty = "n",
            legend = c(
                paste0("Moran's I"),
                paste0("Knee pnt=", round(smoothx[k], 2))
            ),
            col = c(
                "black",
                "chocolate1"
            ),
            lty = c(
                "solid",
                "dashed"
            ),
            lwd = lwd, cex = cex
        )
    }

    return(smoothx[k])
}

#' Find the knee/elbow point in a vector using the Kneedle algorithm.
#'
#' This function uses the Kneedle algorithm to find the index of the knee point
#' in the provided x,y-vectors.
#'
#' @param x numeric vector, x-values.
#' @param y numeric vector, y-values.
#' @param sign +1 for increasing values and  -1 for decreasing values.
#'
#' @return The index of the knee/elbow.
#'
.kneedle <- function(x, y, sign = 1) {
    if (length(x) != length(y)) {
        stop("error in internal function .kneedle; x and y of different lengths.\n")
    }

    start <- c(x[1], y[1])
    end <- c(x[length(x)], y[length(y)])

    k <- which.max(lapply(1:length(x), function(i) {
        sign * -1 * .dist2d(
            c(x[i], y[i]),
            start,
            end
        )
    }))

    k
}

# Compute signed perpendicular distance to the line through b and c for Kneedle.
.dist2d <- function(a, b, c) {
    v1 <- b - c
    v2 <- a - b
    m <- cbind(v1, v2)
    d <- det(m) / sqrt(sum(v1 * v1))
    d
}

#'  Maximum curvature
#'
#' Finds the maximum curvature (elbow point) of vector of values representing a curve by finding the maximum distance from the
#' curve to the line drawn between the peak and tail of that curve. **Deprecated**.
#'
#' @param x    a numeric vector.
#' @param plot a logical to plot the result for validation purposes. Defaults to FALSE.
#'
#'
#' @return Returns the maximum curvature threshold (elbow point) of `x`.
#'
#'
#' @keywords internal
#'
#' @author Denis Abu Sammour, \email{d.abu-sammour@hs-mannheim.de}
#'
#' @references \url{https://en.wikipedia.org/wiki/Unimodal_thresholding}
#' @references \url{https://en.wikipedia.org/wiki/Distance_from_a_point_to_a_line}
#'
#'

.getMaxCurve <- function(x, y, plot = FALSE) {
    if (length(x) != length(y)) {
        stop("x and y have different lengths.")
    }

    # find the coordinates of the max bin (peak) and the last bin (tail)
    hpIdx <- which.max(y) # high point in y
    lpIdx <- which.min(y) # low point in y

    hp <- c(x = x[hpIdx], y = y[hpIdx])
    lp <- c(x = x[lpIdx], y = y[lpIdx])

    allPoints <- data.frame(x = x, y = y)

    searchSpace <- unname(unlist(apply(allPoints,
        1,
        FUN = function(x, p1 = hp, p2 = lp) {
            # ref: https://en.wikipedia.org/wiki/Distance_from_a_point_to_a_line #
            # suppose you have a line defined by two points P1 and P2, the the
            # distance from point x to the line is defined (in 2D) by

            abs(((p2[2] - p1[2]) * x[1]) - ((p2[1] - p1[1]) * x[2]) + (p2[1] * p1[2]) - (p2[2] * p1[1]) /
                sqrt(sum((p2 - p1)**2)))
        }
    )))

    if (lpIdx < hpIdx) {
        if (lpIdx != 1) {
            searchSpace[1:lpIdx] <- NA
        }
        if (hpIdx != length(x)) {
            searchSpace[hpIdx:length(x)] <- NA
        }
    } else {
        if (hpIdx != 1) {
            searchSpace[1:hpIdx] <- NA
        }
        if (lpIdx != length(x)) {
            searchSpace[lpIdx:length(x)] <- NA
        }
    }

    maxCurveIdx <- which.max(searchSpace)

    r <- x[maxCurveIdx]

    if (plot) {
        plot(
            x = x, y = y, type = "l", main = "Maximum Curvature",
            xlab = "x", ylab = "y"
        )
        points(rbind(hp, lp, data.frame(x = r, y = y[maxCurveIdx])),
            col = c("red", "red", "green"), cex = 1, pch = 19
        )
        lines(x = rbind(hp, lp), col = "red", lty = 2)
    }

    return(r)
}
