#' Plot molecular Probability Maps
#'
#' A method to plot MPMs with different combinations.
#'
#' @param x S3 object of type `molProbMap`.
#' @param what What to plot, c("detailed", "analytePointPattern", "csrPointPattern", "analyteDensityImage",
#' "csrDensityImage", "kdeIntensitiesDistr", "MPM"). The "detailed" option plots all options.
#' @param densityAsBase a logical, if set to `TRUE`, the base image, ontop of which
#' hotspot/coldspot contours are plotted, is taken from the estimated density image
#' of m/z MOI. Otherwise (default), the Gaussian-weighted ion image is used.
#' @param sppArgs A named list of arguments passed to \code{plotAnalyte} for
#'   "analytePointPattern" and "csrPointPattern". The default palette is viridis;
#'   use \code{list(colourPal = "inferno")} for the previous palette.
#' @param imageArgs A named list of arguments passed to \code{plotImg} for
#'   "analyteDensityImage", "csrDensityImage" and "MPM". The default palette is
#'   viridis; use \code{list(colourPal = "inferno")} for the previous palette.
#' @param fArgs a named list of arguments to be passed to `base::plot` for plotting
#' "kdeIntensitiesDistr". There are sensible defaults.
#' @param rescale logical, whether to scale the intensities of the output plot
#' to the existing (0,10] display interval.
#' @param smooth logical, whether to apply image smoothing via an isotropic
#' Gaussian kernel.
#' @param zero.rm logical, whether to remove zero-valued pixels from the intensity
#' image.
#' @param signifArea a character indicating which significance area to plot i.e. c("both", "hotspot", "coldspot").
#' @param ionImage an optional rastered image of type `im` of the corresponding "regular"
#' ion image, used for comparison. Could be generated via `moleculaR::searchAnalyte(..., wMethod = "sum")`
#' and subsequently using `pixellate`.
#' @param figLegend Whether to show the \code{Hotspot} and \code{Coldspot}
#'   contour legend. It is centered in the bottom margin, with its top 0.25 inches
#'   below the plot region. Leave enough bottom margin when customizing \code{par}.
#' @param lwd.signifArea numeric, the width of the hotspot and coldspot contours.
#' @param col.hotspot Color of the dashed hotspot contour and its legend entry
#'   (default red). A wider white underlay separates the contour from the image.
#' @param col.coldspot Color of the dashed coldspot contour and its legend entry
#'   (default blue). A wider white underlay separates the contour from the image.
#' @param ... Additional image plotting arguments, merged with imageArgs.
#'
#' @return nothing, plots only.
#'
#' @method plot molProbMap
#'
#' @export
#'
plot.molProbMap <- function(x,
                            what = "detailed",
                            densityAsBase = FALSE,
                            sppArgs = list(),
                            imageArgs = list(),
                            fArgs = list(),
                            rescale = TRUE,
                            smooth = FALSE,
                            zero.rm = FALSE,
                            signifArea = "both",
                            ionImage = NA,
                            figLegend = TRUE,
                            lwd.signifArea = 5,
                            col.hotspot = "red",
                            col.coldspot = "blue", ...) {
    # checks
    obj <- x
    imageArgs <- .mergeArgs(list(...), imageArgs)
    if (!(signifArea %in% c("hotspot", "coldspot", "both"))) {
        stop("'signifArea' must be one of c('hotspot', 'coldspot', 'both').\n")
    }

    switch(what,
        "analytePointPattern" = {
            if (rescale) {
                obj$sppMoi <- .rescale(obj$sppMoi)
            }

            # workout the plotting arguments

            # call the plotting function
            do.call(plotAnalyte, c(list(obj = obj$sppMoi), sppArgs))
        },
        "csrPointPattern" = {
            if (rescale) {
                obj$csrMoi <- .rescale(obj$csrMoi)
            }

            # workout the plotting arguments

            # call the plotting function
            do.call(plotAnalyte, c(list(obj = obj$csrMoi), sppArgs))
        },
        "analyteDensityImage" = {
            if (rescale) {
                obj$rhoMoi <- .rescale(obj$rhoMoi)
            }

            # workout the plotting arguments
            imageDefaults <- list(main = expression(paste(rho["MOI"], "(x,y)")))

            imageArgs <- .mergeArgs(imageArgs, imageDefaults)

            # call the plotting function
            do.call(plotImg, c(list(obj = obj$rhoMoi), imageArgs))
        },
        "csrDensityImage" = {
            if (rescale) {
                obj$rhoCsr <- .rescale(obj$rhoCsr)
            }

            # workout the plotting arguments
            imageDefaults <- list(main = expression(paste(rho["CSR"], "(x,y)")))

            imageArgs <- .mergeArgs(imageArgs, imageDefaults)

            # call the plotting function
            do.call(plotImg, c(list(obj = obj$rhoCsr), imageArgs))
        },
        "kdeIntensitiesDistr" = {
            if (rescale) {
                obj$rhoMoi <- .rescale(obj$rhoMoi)
                obj$rhoCsr <- .rescale(obj$rhoCsr)
            }

            fmoi <- density(c(obj$rhoMoi$v), na.rm = TRUE)
            fcsr <- density(c(obj$rhoCsr$v), na.rm = TRUE)
            muCsr <- mean(obj$rhoCsr$v, na.rm = TRUE)
            sigmaCsr <- sd(obj$rhoCsr$v, na.rm = TRUE)
            lowerCutoff <- qnorm(0.05, muCsr, sigmaCsr)
            upperCutoff <- qnorm(0.05, muCsr, sigmaCsr, lower.tail = FALSE)

            ymax <- max(max(fmoi$y), max(fcsr$y))
            ymin <- min(min(fmoi$y), min(fcsr$y))
            xmax <- max(max(fmoi$x), max(fcsr$x))
            xmin <- min(min(fmoi$x), min(fcsr$x))

            # workout the plotting arguments
            fDefaults <- list(
                main = bquote(f[CSR] * (k) ~ and ~ f[MOI] * (k) ~ at ~ bw == .(obj$bw)),
                col = "black",
                ylim = c(ymin, ymax),
                xlim = c(xmin, xmax),
                xlab = "Intensities",
                ylab = "Density",
                bty = "n",
                lwd = 3
            )

            fArgs <- .mergeArgs(fArgs, fDefaults)

            # call the plotting function
            do.call(plot, c(list(fcsr), fArgs))

            lines(fmoi, col = "forestgreen", lwd = fArgs$lwd)

            polygon(
                x = c(upperCutoff, xmax, xmax, upperCutoff),
                y = c(ymin, ymin, ymax, ymax), col = spatstat.geom::to.transparent("coral2", 0.5),
                border = NA
            )

            polygon(
                x = c(xmin, lowerCutoff, lowerCutoff, xmin),
                y = c(ymin, ymin, ymax, ymax), col = spatstat.geom::to.transparent("cornflowerblue", 0.5),
                border = NA
            )

            polygon(
                x = c(fcsr$x[fcsr$x >= upperCutoff], upperCutoff),
                y = c(fcsr$y[fcsr$x >= upperCutoff], 0),
                col = spatstat.geom::to.transparent("red", 0.5),
                border = NA
            )

            polygon(
                x = c(fcsr$x[fcsr$x <= lowerCutoff], lowerCutoff),
                y = c(fcsr$y[fcsr$x <= lowerCutoff], 0),
                col = spatstat.geom::to.transparent("blue", 0.5),
                border = NA
            )

            if (figLegend) {
                legend("topright",
                    legend = c(
                        expression(paste(italic(f["CSR"]), italic("(k)"))),
                        expression(paste(italic(f["MOI"]), italic("(k)")))
                    ),
                    lty = c("solid"), lwd = 2,
                    col = c("black", "forestgreen"),
                    bty = "n", horiz = FALSE
                )
            }
        },
        "MPM" = {
            if (densityAsBase) {
                imgMpm <- obj$rhoMoi
            } else {
                if (smooth) {
                    imgMpm <- spp2im(obj$sppMoi, zero.rm = zero.rm)
                    imgMpm <- spatstat.explore::Smooth.im(imgMpm,
                        sigma = 0.5,
                        bleed = FALSE, normalise = TRUE
                    )
                } else {
                    imgMpm <- spp2im(obj$sppMoi, zero.rm = zero.rm)
                }
            }

            if (rescale) {
                imgMpm <- .rescale(imgMpm)
            }

            # workout the plotting arguments
            imageDefaults <- list(main = NULL)

            imageArgs <- .mergeArgs(imageArgs, imageDefaults)

            # fix title
            if (is.null(imageArgs$main)) {
                if (length(obj$sppMoi$metaData$mzVals) > 1) {
                    imageArgs$main <- paste0("CPPM of ", length(obj$sppMoi$metaData$mzVals), " m/z Values")
                } else {
                    mz <- ifelse(is.numeric(obj$sppMoi$metaData$mzVals),
                        as.character(round(obj$sppMoi$metaData$mzVals, 4)),
                        obj$sppMoi$metaData$mzVals
                    ) # to account for simulation cases

                    imageArgs$main <- paste0("m/z ", mz, " MPM")
                }
            }

            # call the plotting function
            do.call(plotImg, c(list(obj = imgMpm), imageArgs))

            # Keep a wider white underlay for contrast across the full palette.
            if (signifArea == "both" | signifArea == "hotspot") {
                spatstat.geom::plot.owin(obj$hotspotpp$window, col = rgb(1, 1, 1, 0.0), border = "white", lwd = lwd.signifArea, add = TRUE)
                spatstat.geom::plot.owin(obj$hotspotpp$window, col = rgb(1, 1, 1, 0.0), border = col.hotspot, lwd = lwd.signifArea / 2, lty = "dashed", add = TRUE)
            }

            if (signifArea == "both" | signifArea == "coldspot") {
                spatstat.geom::plot.owin(obj$coldspotpp$window, col = rgb(1, 1, 1, 0.0), border = "white", lwd = lwd.signifArea, add = TRUE)
                spatstat.geom::plot.owin(obj$coldspotpp$window, col = rgb(1, 1, 1, 0.0), border = col.coldspot, lwd = lwd.signifArea / 2, lty = "dashed", add = TRUE)
            }

            if (figLegend) {
                # A physical margin gap also works with reversed MSI y axes and
                # aspect-ratio padding; a data-relative inset can overlap tissue.
                legendY <- graphics::grconvertY(
                    graphics::grconvertY(0, from = "npc", to = "inches") - 0.25,
                    from = "inches", to = "user"
                )
                legend(graphics::grconvertX(0.5, from = "npc", to = "user"), legendY,
                    legend = c("Hotspot", "Coldspot"), lty = "dashed",
                    col = c(col.hotspot, col.coldspot), bty = "n", horiz = TRUE,
                    xjust = 0.5, yjust = 1, xpd = NA
                )
            }
        },
        "detailed" = {
            if (obj$sppMoi$n > 30000) {
                cat("plotting ", format(obj$sppMoi$n, big.mark = ","), " points - this takes time! \n")
            }

            par(mfrow = c(3, 2))

            plot(
                x = obj, what = "csrPointPattern",
                densityAsBase = densityAsBase,
                sppArgs = sppArgs,
                imageArgs = imageArgs,
                fArgs = fArgs,
                rescale = rescale,
                signifArea = signifArea,
                ionImage = ionImage,
                figLegend = figLegend,
                lwd.signifArea = lwd.signifArea,
                col.hotspot = col.hotspot,
                col.coldspot = col.coldspot
            )

            plot(
                x = obj, what = "analytePointPattern",
                densityAsBase = densityAsBase,
                sppArgs = sppArgs,
                imageArgs = imageArgs,
                fArgs = fArgs,
                rescale = rescale,
                signifArea = signifArea,
                ionImage = ionImage,
                figLegend = figLegend,
                lwd.signifArea = lwd.signifArea,
                col.hotspot = col.hotspot,
                col.coldspot = col.coldspot
            )

            plot(
                x = obj, what = "csrDensityImage",
                densityAsBase = densityAsBase,
                sppArgs = sppArgs,
                imageArgs = imageArgs,
                fArgs = fArgs,
                rescale = rescale,
                signifArea = signifArea,
                ionImage = ionImage,
                figLegend = figLegend,
                lwd.signifArea = lwd.signifArea,
                col.hotspot = col.hotspot,
                col.coldspot = col.coldspot
            )

            plot(
                x = obj, what = "analyteDensityImage",
                densityAsBase = densityAsBase,
                sppArgs = sppArgs,
                imageArgs = imageArgs,
                fArgs = fArgs,
                rescale = rescale,
                signifArea = signifArea,
                ionImage = ionImage,
                figLegend = figLegend,
                lwd.signifArea = lwd.signifArea,
                col.hotspot = col.hotspot,
                col.coldspot = col.coldspot
            )

            if (identical(ionImage, NA)) {
                plot(
                    x = obj, what = "kdeIntensitiesDistr",
                    densityAsBase = densityAsBase,
                    sppArgs = sppArgs,
                    imageArgs = imageArgs,
                    fArgs = fArgs,
                    rescale = rescale,
                    signifArea = signifArea,
                    ionImage = ionImage,
                    figLegend = figLegend,
                    lwd.signifArea = lwd.signifArea,
                    col.hotspot = col.hotspot,
                    col.coldspot = col.coldspot
                )
            }

            plot(
                x = obj, what = "MPM",
                densityAsBase = densityAsBase,
                sppArgs = sppArgs,
                imageArgs = imageArgs,
                fArgs = fArgs,
                rescale = rescale,
                zero.rm = zero.rm,
                smooth = smooth,
                signifArea = signifArea,
                ionImage = ionImage,
                figLegend = figLegend,
                lwd.signifArea = lwd.signifArea,
                col.hotspot = col.hotspot,
                col.coldspot = col.coldspot
            )

            if (!(identical(ionImage, NA))) {
                if (rescale) {
                    ionImage <- .rescale(ionImage)
                }

                # workout the plotting arguments
                imageDefaults <- list(main = "Corresponding Ion Image")

                imageArgs <- .mergeArgs(imageArgs, imageDefaults)

                # call the plotting function
                do.call(plotImg, c(list(obj = ionImage), imageArgs))
            }
        },
        stop(
            "argument 'what' must be one of c('detailed', 'analytePointPattern', 'csrPointPattern', ",
            "'analyteDensityImage','csrDensityImage', 'kdeIntensitiesDistr' or 'MPM').\n"
        )
    )
}

# merge default arguments with provided ones
# Both inputs are named lists; supplied names take precedence over defaults.
.mergeArgs <- function(providedArgs, defaultArgs) {
    if (length(providedArgs) == 0) {
        providedArgs <- defaultArgs
    } else {
        providedArgs <- c(providedArgs, defaultArgs[!(names(defaultArgs) %in% names(providedArgs))])
    }

    return(providedArgs)
}
