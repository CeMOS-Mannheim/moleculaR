#' Plot analytePointPattern
#'
#' A method to plot `anlaytePointPattern` objects. This calls `plot.ppp` with
#' pre-defined defaults. For more control over the plotting please use `plot.ppp`.
#'
#' @param obj S3 object of type `anlaytePointPattern` (and `spp`).
#' @param colourPal the colourmap to be used, see `?viridis::viridis_pal`.
#' @param uniformCol a character specifying a single colour. This will override `colourPal`.
#' @param transpFactor Transparency fraction. Numerical value or vector of values between 0 and 1,
#' giving the opaqueness of a colour. A fully opaque colour has `transpFactor=1`.
#' @param rescale logical, whether to scale the intensities of the output plot
#' to [0,1] interval.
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
plotAnalyte <- function(obj, colourPal = "inferno", uniformCol = NULL, transpFactor = 1,
                        rescale = TRUE, pch = 19, size = 0.4, main = NULL,
                        leg.side = "right", leg.args = list(cex = 3, cex.axis = 1.25), ...){

      if(!("analytePointPattern" %in% class(obj))){
            stop("provided obj is not of type 'analytePointPattern'. \n")
      }

      if(obj$n > 30000) {
            cat("plotting ", format(obj$n, big.mark = ","), " points - this takes time! \n")
      }

      if(is.null(main)){
            if(length(obj$metaData$mzVals) > 1){
                  main <- paste0("Collective SPP of ", length(obj$metaData$mzVals)," m/z Values")
            } else{
                  mz <- ifelse(is.numeric(obj$metaData$mzVals),
                               as.character(round(obj$metaData$mzVals, 4)),
                               obj$metaData$mzVals) # to account for simulation cases

                  main <- paste0("m/z ", mz)
            }

      }

      # msi uses reversed y axis
      args <- list(...)

      if("ylim" %in% names(args)){
            yrange <- rev(args[["ylim"]])
      } else {
            yrange <- rev(obj$window$yrange)
      }

      if(obj$n == 0){

            spatstat.geom::plot.ppp(obj, use.marks = TRUE, which.marks = "intensity",
                     ylim = yrange,
                     main = main)

      } else{

            if(is.null(uniformCol)){

                  if(rescale){

                        obj <- .rescale(obj)
                  }


                  colfun <- spatstat.geom::colourmap(col = spatstat.geom::to.transparent((viridis::viridis_pal(option = colourPal)(100)), transpFactor),
                                      range = range(obj$marks$intensity))

                  spatstat.geom::plot.ppp(obj, use.marks = TRUE, which.marks = "intensity",
                           ylim = yrange,
                           main = main,
                           symap = spatstat.geom::symbolmap(pch = pch,
                                             cols = colfun,
                                             size = size,
                                             range = range(obj$marks$intensity)),
                           leg.side = leg.side,
                           leg.args = leg.args,
                           ...) # colors according to intensity

            } else{

                  if(rescale){

                        obj <- .rescale(obj)
                  }

                  col <- spatstat.geom::to.transparent(uniformCol, transpFactor)

                  spatstat.geom::plot.ppp(obj, use.marks = TRUE, which.marks = "intensity",
                           ylim = yrange,
                           main = main,
                           symap = spatstat.geom::symbolmap(pch = pch,
                                             cols = col,
                                             size = size),
                           leg.side = leg.side,
                           leg.args = leg.args,
                           ...)

            }


      }

}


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
                    irange = NULL, ribargs = list(las = 2, cex.axis =1.25),
                    ribsep = 0.05, ...){

      if(class(obj) != "im"){
            stop("provided obj must be of type 'im'.\n")
      }

      # msi uses reversed y axis
      imageArgs <- list(...)

      if("ylim" %in% names(imageArgs)){
            yrange <- rev(imageArgs[["ylim"]])
      } else {
            yrange <- rev(obj$yrange)
      }


      if(is.null(uniformCol)){

            if(smooth){
                  obj <- spatstat.explore::Smooth.im(obj, sigma = 0.5,
                                   bleed = FALSE, normalise = TRUE)
            }

            if(rescale & is.null(irange)){

                  obj <- .rescale(obj)
            }

            if(is.null(irange)){
                  irange <- range(obj$v, na.rm = T)
            }



            spatstat.geom::plot.im(x = obj,
                    col = spatstat.geom::colourmap(spatstat.geom::to.transparent((viridis::viridis_pal(option = colourPal)(100)), transpFactor),
                                    range = irange),
                    ylim = yrange,
                    box = FALSE,
                    ribargs = ribargs,
                    ribsep = ribsep,
                    ...)


      } else{



            col <- spatstat.geom::to.transparent(uniformCol, transpFactor)


            spatstat.geom::plot.im(x = obj,
                    col = col,
                    ylim = yrange,
                    box = FALSE,
                    ribargs = ribargs,
                    ribsep = ribsep,
                    ...)

      }



}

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
#' @param sppArgs a named list of arguments to be passed to `plotAnalyte` or plotting
#' "analytePointPattern" and "csrPointPattern". There are sensible defaults.
#' @param imageArgs a named list of arguments to be passed to `spatstat.geom::plot.im` for plotting
#' "analyteDensityImage", "csrDensityImage" and "MPM". There are sensible defaults.
#' @param fArgs a named list of arguments to be passed to `base::plot` for plotting
#' "kdeIntensitiesDistr". There are sensible defaults.
#' @param rescale logical, whether to scale the intensities of the output plot
#' to [0,1] interval.
#' @param smooth logical, whether to apply image smoothing via an isotropic
#' Gaussian kernel.
#' @param zero.rm logical, whether to remove zero-valued pixels from the intensity
#' image.
#' @param signifArea a character indicating which significance area to plot i.e. c("both", "hotspot", "coldspot").
#' @param ionImage an optional rastered image of type `im` of the corresponding "regular"
#' ion image, used for comparison. Could be generated via `moleculaR::searchAnalyte(..., wMethod = "sum")`
#' and subsequently using `pixellate`.
#' @param figLegend logical, whether to show the hotspot and coldspot legends.
#' @param lwd.signifArea numeric, the width of the hotspot and coldspot contours.
#' @param col.hotspot a character specifying the color of the hotspot contour.
#' @param col.coldspot a character specifying the color of the coldspot contour.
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
                            col.coldspot = "blue", ...){

      # checks
      obj <- x
      imageArgs <- .mergeArgs(list(...), imageArgs)
      if(!(signifArea %in% c("hotspot", "coldspot", "both"))){
            stop("'signifArea' must be one of c('hotspot', 'coldspot', 'both').\n")
      }



      switch (what,
              "analytePointPattern" = {

                    if(rescale){
                          obj$sppMoi <- .rescale(obj$sppMoi)
                    }

                    # workout the plotting arguments
                    # sppDefaults    <- list(colourPal = "inferno", uniformCol = NULL, transpFactor = 1,
                    #                        pch = 19, size = 0.4, main = NULL)
                    # sppArgs        <- .mergeArgs(sppArgs, sppDefaults)

                    # call the plotting function
                    do.call(plotAnalyte, c(list(obj = obj$sppMoi), sppArgs))


              },
              "csrPointPattern" = {

                    if(rescale){
                          obj$csrMoi <- .rescale(obj$csrMoi)
                    }

                    # workout the plotting arguments
                    # sppDefaults    <- list(colourPal = "inferno", uniformCol = NULL, transpFactor = 1,
                    #                        pch = 19, size = 0.4, main = NULL)
                    # sppArgs        <- .mergeArgs(sppArgs, sppDefaults)



                    # call the plotting function
                    do.call(plotAnalyte, c(list(obj = obj$csrMoi), sppArgs))


              },
              "analyteDensityImage" = {

                    if(rescale){
                          obj$rhoMoi <- .rescale(obj$rhoMoi)
                    }

                    #workout the plotting arguments
                    imageDefaults  <- list(main = expression(paste(rho["MOI"], "(x,y)")))

                    imageArgs      <- .mergeArgs(imageArgs, imageDefaults)


                    # call the plotting function
                    do.call(plotImg, c(list(obj = obj$rhoMoi), imageArgs))


              },
              "csrDensityImage" = {

                    if(rescale){
                          obj$rhoCsr <- .rescale(obj$rhoCsr)
                    }

                    # workout the plotting arguments
                    imageDefaults  <- list(main = expression(paste(rho["CSR"], "(x,y)")))

                    imageArgs      <- .mergeArgs(imageArgs, imageDefaults)




                    # call the plotting function
                    do.call(plotImg, c(list(obj = obj$rhoCsr), imageArgs))


              },
              "kdeIntensitiesDistr" = {

                    if(rescale){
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

                    # Create two panels side by side
                    #layout(t(1:1), widths=c(5,1))

                    # Set margins and turn all axis labels horizontally (with `las=1`)
                    #par(mar=rep(3, 4), oma=rep(4, 4), las=1)

                    # workout the plotting arguments
                    fDefaults  <- list(main = bquote(f[CSR]*(k) ~ and ~ f[MOI]*(k) ~ at ~ bw==.(obj$bw)),
                                       col = "black",
                                       ylim = c(ymin, ymax),
                                       xlim = c(xmin, xmax),
                                       xlab = "Intensities",
                                       ylab = "Density",
                                       bty = "n",
                                       lwd = 3)

                    fArgs      <- .mergeArgs(fArgs, fDefaults)

                    # call the plotting function
                    do.call(plot, c(list(fcsr), fArgs))


                    lines(fmoi, col =  "forestgreen", lwd = fArgs$lwd)

                    polygon(x = c(upperCutoff, xmax, xmax, upperCutoff),
                            y = c(ymin, ymin, ymax, ymax), col = spatstat.geom::to.transparent("coral2", 0.5),
                            border = NA)

                    polygon(x = c(xmin, lowerCutoff, lowerCutoff, xmin),
                            y = c(ymin, ymin, ymax, ymax), col = spatstat.geom::to.transparent("cornflowerblue", 0.5),
                            border = NA)

                    polygon(x = c(fcsr$x[fcsr$x >= upperCutoff],  upperCutoff),
                            y = c(fcsr$y[fcsr$x >= upperCutoff],  0),
                            col = spatstat.geom::to.transparent("red", 0.5),
                            border = NA)

                    polygon(x = c(fcsr$x[fcsr$x <= lowerCutoff], lowerCutoff),
                            y = c(fcsr$y[fcsr$x <= lowerCutoff],  0),
                            col = spatstat.geom::to.transparent("blue", 0.5),
                            border = NA)

                    if(figLegend){
                          legend("topright", legend = c(expression(paste(italic(f["CSR"]), italic("(k)"))),
                                                        expression(paste(italic(f["MOI"]), italic("(k)")))),
                                 lty = c("solid"), lwd = 2,
                                 col = c("black", "forestgreen"),
                                 bty = "n", horiz = FALSE)
                    }


              },
              "MPM" = {

                    #spwin <- obj$sppMoi$window

                    if(densityAsBase){

                          imgMpm <- obj$rhoMoi

                    } else {

                          if(smooth){
                                imgMpm <- spp2im(obj$sppMoi, zero.rm = zero.rm)
                                imgMpm <- spatstat.explore::Smooth.im(imgMpm, sigma = 0.5,
                                                    bleed = FALSE, normalise = TRUE)
                          }else{
                                imgMpm <- spp2im(obj$sppMoi, zero.rm = zero.rm)
                          }
                    }

                    if(rescale){
                          imgMpm <- .rescale(imgMpm)
                    }

                    # workout the plotting arguments
                    imageDefaults  <- list(main = NULL)

                    imageArgs      <- .mergeArgs(imageArgs, imageDefaults)

                    # fix title
                    if(is.null(imageArgs$main)){
                          if(length(obj$sppMoi$metaData$mzVals) > 1){
                                imageArgs$main <- paste0("CPPM of ", length(obj$sppMoi$metaData$mzVals)," m/z Values")
                          } else{
                                mz <- ifelse(is.numeric(obj$sppMoi$metaData$mzVals),
                                             as.character(round(obj$sppMoi$metaData$mzVals, 4)),
                                             obj$sppMoi$metaData$mzVals) # to account for simulation cases

                                imageArgs$main <- paste0("m/z ", mz, " MPM")
                          }
                    }



                    # call the plotting function
                    do.call(plotImg, c(list(obj = imgMpm), imageArgs))


                    if(signifArea == "both" | signifArea == "hotspot"){
                          spatstat.geom::plot.owin(obj$hotspotpp$window, col = rgb(1,1,1,0.0), border = "white", lwd = lwd.signifArea,  add = TRUE)
                          spatstat.geom::plot.owin(obj$hotspotpp$window, col = rgb(1,1,1,0.0), border = col.hotspot, lwd = lwd.signifArea/2, lty = "dashed",add = TRUE)
                    }

                    if(signifArea == "both" | signifArea == "coldspot"){
                          spatstat.geom::plot.owin(obj$coldspotpp$window, col = rgb(1,1,1,0.0), border = "white", lwd = lwd.signifArea,  add = TRUE)
                          spatstat.geom::plot.owin(obj$coldspotpp$window, col = rgb(1,1,1,0.0), border = col.coldspot, lwd = lwd.signifArea/2, lty = "dashed",add = TRUE)
                    }

                    if(figLegend){
                          legend("bottom", legend = c("Analyte Hotspot", "Analyte Coldspot"), lty = c("dashed"),
                                 col = c("red", "blue"), bty = "n", horiz = TRUE, inset = c(-0.5,0))

                    }


              },
              "detailed" = {

                    if(obj$sppMoi$n > 30000) {
                          cat("plotting ", format(obj$sppMoi$n, big.mark = ","), " points - this takes time! \n")
                    }

                    par(mfrow = c(3, 2))

                    plot(obj = obj, what = "csrPointPattern",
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
                         col.coldspot = col.coldspot)

                    plot(obj = obj, what = "analytePointPattern",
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
                         col.coldspot = col.coldspot)

                    plot(obj = obj, what = "csrDensityImage",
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
                         col.coldspot = col.coldspot)

                    plot(obj = obj, what = "analyteDensityImage",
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
                         col.coldspot = col.coldspot)

                    if(identical(ionImage, NA)){
                          plot(obj = obj, what = "kdeIntensitiesDistr",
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
                               col.coldspot = col.coldspot)
                    }

                    plot(obj = obj, what = "MPM",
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
                         col.coldspot = col.coldspot)

                    if(!(identical(ionImage, NA))){

                          if(rescale){
                                ionImage <- .rescale(ionImage)
                          }

                          # workout the plotting arguments
                          imageDefaults  <- list(main = "Corresponding Ion Image")

                          imageArgs      <- .mergeArgs(imageArgs, imageDefaults)



                          # call the plotting function
                          do.call(plotImg, c(list(obj = ionImage), imageArgs))

                    }


              },
              stop("argument 'what' must be one of c('detailed', 'analytePointPattern', 'csrPointPattern', ",
                   "'analyteDensityImage','csrDensityImage', 'kdeIntensitiesDistr' or 'MPM').\n")
      )

}

# merge default arguments with provided ones
# providedArgs and defualt args are named lists
.mergeArgs <- function(providedArgs, defaultArgs){

      if(length(providedArgs) == 0){
            providedArgs <- defaultArgs
      } else {
            providedArgs <- c(providedArgs, defaultArgs[!(names(defaultArgs) %in% names(providedArgs))])
      }

      return(providedArgs)
}
