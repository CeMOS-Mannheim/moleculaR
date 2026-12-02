#' Calculate Gaussian bandwidth based on spatial autocorrelation - `spAutoCor`
#'
#' This function computes the Gaussian bandwidth based on sensitivity analysis of spatial autocorrlation.
#' This is used internally in `moleculaR::probMap`.
#'
#' @param sppMoi 	   The spatial point pattern, object of type `ppp`.
#' @param bw        bandwidth steps at which to compute density and the corresponding Moran's I statistic.
#' @param plot      whether to plot the result.
#' @param verbose   whether to output progress.
#' @param ... arguments passed to `plot` for bandwidth plotting.
#' @return
#' A numeric, the estimated Gaussian bandwidth.
#'
#' @export
#' @keywords spatial

.bw.spAutoCorr <- function(sppMoi, bw = c(0.5, seq(1, 9, 1)),
                           plot = FALSE, verbose = FALSE, ...) {
    # create a dataframe to hold the results
    bwdf <- data.frame(bw = bw, moransI = numeric(length(bw)))
    win <- spatstat.geom::as.mask(sppMoi$window, dimyx = c(
        diff(sppMoi$window$yrange),
        diff(sppMoi$window$xrange)
    ))

    if (is.null(sppMoi$marks$intensity)) {
        stop("sppMoi does not have intensity weights")
    }

    # to show progress
    if (verbose) {
        pb <- utils::txtProgressBar(min = min(bw), max = max(bw), width = 20, style = 3)
    }

    bwdf <- lapply(bw, function(bwi) {
        if (verbose) {
            utils::setTxtProgressBar(pb, bwi)
        }

        # create a density map for the image
        rhoMoi <- spatstat.explore::density.ppp(
            x = sppMoi, sigma = bwi,
            weights = sppMoi$marks$intensity,
            W = win
        )

        moransppMoi <- raster::Moran(raster::raster(rhoMoi))

        return(data.frame(bw = bwi, moransI = moransppMoi))
    })

    if (verbose) {
        close(pb)
    }

    bwdf <- do.call("rbind", bwdf)

    # compute the elbow point
    ep <- kneePoint(
        x = bwdf$bw, y = bwdf$moransI,
        plot = plot, ...
    )

    if (verbose) {
        cat("done.\n")
    }

    return(c(bw = ep))
}
