#' Calculate molecular probablity maps
#'
#' This function creates molecular probability maps from a given spatial point pattern representation.
#'
#' @param sppMoi The analyte spatial point pattern. For an existing ion image
#' matrix or array, first convert it with \code{\link{ionImage2spp}}.
#' @param bw Gaussian kernel standard deviation in the spatial coordinates' units.
#'   Defaults to a fixed 2.25, an empirical starting point for unit-spaced pixel
#'   coordinates. A positive numeric scalar uses that fixed bandwidth without
#'   selection. Use \code{"auto"} to request selection with \code{bwMethod};
#'   \code{spAutoCor} then uses the historical candidates \code{seq(0.5, 10)}.
#'   A positive numeric vector in increasing order supplies custom candidates.
#' @param edgeCorrection   a logical. Whether to apply edge correction through
#' erosion by calling `spatstat.geom::erosion`. This could be beneficial for
#' removing edge artifacts which might otherwise impact the result.
#' @param bwMethod Automatic selection method: \code{"spAutoCor"} selects the
#'   elbow of the Moran's I sensitivity curve; \code{"scott"} uses the isotropic
#'   Scott rule. Explicitly supplying this argument while omitting \code{bw}
#'   requests automatic selection. An explicitly supplied numeric scalar
#'   \code{bw} takes precedence over this argument.
#' @param diagPlots    whether to plot the Gaussian bw selection procedure, ignored when \code{bwMethod = "scott"}.
#' @param reference   An sppMoi object that is designated as the "control" or "null" alternative of \code{sppMoi}. If supplied the
#' csrMoi model will be generated from the intensities of this object.
#' @param csrMoi       Pre-computed wighted csrMoi model corresponding to the given sppMoi. This
#' could be useful when generating hotspot-bw curves. For internal use only.
#' @param pvalThreshold The p-value threshold to be used for the hypothesis testing.
#' @param pvalCorrection The method used for p-values correction, see '?p.adjust' for more details.
#' @param seed    a single value, interpreted as integer or `NULL` (default) controlling the process of random
#' number generation. If set, ensures that the same CSR model is generated at different runs for the
#' same input `sppMoi`
#' @param verbose   whether to output progress.
#' @param ... arguments passed to `plot` for bandwidth plotting when `bwMethod="spAutoCor"`.

#' @return
#' An S3 object of type molProbMap with the following entries \cr
#' \itemize{
#'   \item bw: fixed or selected Gaussian bandwidth actually used.
#'   \item sppMoi: the input point pattern, with optional edge erosion applied.
#'   \item csrMoi: calculated complete spatial randomness model for the input sppMoi.
#'   \item rhoMoi: density image of the input point pattern sppMoi.
#'   \item rhoCsr: density image of the computed csrMoi pattern.
#'   \item hotspotpp: the remaining points (type 'ppp') which lie within the hotspot mask as a spatial point pattern.
#'   \item hotspotIm: the hotspot image of type 'im'.
#'   \item hotspotMask: the hotspot mask of type 'owin'.
#'   \item coldspotpp: the remaining points (type 'ppp') which lie within the coldspot mask as a spatial point pattern.
#'   \item coldspotIm: the coldspot image of type 'im'.
#'   \item coldspotMask: the coldspot mask of type 'owin'.
#' }
#'
#' @details
#' Changing the bandwidth changes the density estimates and may change
#' hotspot/coldspot classifications. The fixed default is a practical starting
#' point, not a dataset-specific optimum. With unit-spaced pixel coordinates,
#' 2.25 means 2.25 pixels; different physical pixel sizes imply different physical
#' smoothing scales. Rescaled coordinates require a correspondingly rescaled
#' bandwidth. To recover the previous default selection, use \code{bw = "auto"}
#' or \code{bw = seq(0.5, 10)} with \code{bwMethod = "spAutoCor"}.
#'
#' @examples
#' image <- matrix(1, 16, 16)
#' image[5:10, 6:11] <- 20
#' pattern <- ionImage2spp(image)
#' map <- probMap(pattern, seed = 1, verbose = FALSE) # fixed bw = 2.25
#' # Explicit automatic selection:
#' # map <- probMap(pattern, bw = "auto", seed = 1)
#' # map <- probMap(pattern, bwMethod = "scott", seed = 1)
#'
#' @export
#'
probMap <- function(sppMoi,
                    reference = NULL,
                    bw = 2.25,
                    edgeCorrection = FALSE,
                    bwMethod = "spAutoCor",
                    csrMoi = NULL,
                    pvalThreshold = 0.05,
                    pvalCorrection = "BH",
                    diagPlots = FALSE,
                    seed = NULL,
                    verbose = TRUE,
                    ...) {
    if (!("analytePointPattern" %in% class(sppMoi))) {
        stop("sppMoi must be of 'analytePointPattern' and 'ppp' class. \n")
    }

    # Preserve calls that explicitly request a selector but omit bandwidth.
    if (missing(bw) && !missing(bwMethod)) {
        bw <- "auto"
    }
    if (identical(bw, "auto")) {
        bw <- seq(0.5, 10)
    }
    if (!is.numeric(bw) || !length(bw) || any(!is.finite(bw)) ||
        any(bw <= 0) || any(diff(bw) < 0)) {
        stop("bw must be a positive finite numeric scalar, an increasing positive finite numeric vector, or \"auto\".")
    }
    if (length(bw) > 1 && !(is.character(bwMethod) && length(bwMethod) == 1L &&
        !is.na(bwMethod) && bwMethod %in% c("spAutoCor", "scott"))) {
        stop("bwMethod must be one of \"spAutoCor\" or \"scott\".")
    }

    if (sppMoi$n < 100) {
        warning(
            "The supplied sppMoi has too few points (detected peaks). ",
            "Be advised that this might negatively affect the subsequent spatial analysis/results. \n"
        )
    }

    if (is.null(reference)) {
        is.crossTissueCase <- FALSE
    } else {
        is.crossTissueCase <- TRUE

        if (!(spatstat.geom::is.ppp(reference))) {
            stop("Supplied reference is not an ppp object. \n")
        }

        if (!("analytePointPattern" %in% class(reference))) {
            stop("reference must be of 'analytePointPattern' and 'ppp' class. \n")
        }

        if (is.null(reference$marks$intensity)) {
            stop("The supplied reference does not contain intensity info in its marks.\n")
        }

        if (reference$n == 0) {
            stop("The supplied reference is empty (n = 0).\n")
        }

        if (reference$n < 100) {
            warning(
                "The supplied reference has too few points (detected peaks). ",
                "Be advised that this might negatively affect the subsequent eCDF analysis/results. \n"
            )
        }
    }

    set.seed(seed)

    if (edgeCorrection) { # apply slight erosion to edges

        sppMoi <- .erosion(sppMoi)
    }

    if (is.null(csrMoi)) { # if a csr model was not provided

        csrMoi <- .createCSR(sppMoi)
    } else { # if csrMoi is supplied check if intensity-marks are supplied

        if (!("analytePointPattern" %in% class(csrMoi))) {
            stop("csrMoi must be of 'analytePointPattern' and 'ppp' class. \n")
        }

        if (is.null(csrMoi$marks$intensity)) {
            stop("The supplied csrMoi model does not contain intensity info in its marks.\n")
        }
    }

    # compute kernel density bandwidth
    if (length(bw) > 1) {
        bw <- switch(bwMethod,
            spAutoCor = {
                .bw.spAutoCorr(
                    sppMoi = sppMoi,
                    plot = diagPlots,
                    bw = bw,
                    verbose = verbose,
                    ...
                )
            },
            scott = {
                .bw.scott.iso2(sppMoi)
            }
        )
    }
    if (!is.numeric(bw) || length(bw) != 1L || !is.finite(bw) || bw <= 0) {
        stop("Bandwidth selection must return one positive finite numeric value.")
    }

    # statistical testing and pvalue correction

    # probability density function - csr
    rhoCsr <- .rho(spp = csrMoi, sigma = bw)
    # probability density function - MOI
    rhoMoi <- .rho(spp = sppMoi, sigma = bw)

    # hypothesis testing for spatial autocorrelation ##

    # probability values for coldspots (lower tail test) - coldspot
    pvalsLwrSpatial <- .spatialHTest(rhoCsr, rhoMoi, pvalCorrection, TRUE)
    # probability values for hotspot (upper tail test) - hotspot
    pvalsUprSpatial <- .spatialHTest(rhoCsr, rhoMoi, pvalCorrection, FALSE)

    # if a reference spp was provided an additional test should be carried out
    # to test the likelihood of each intensity in the test tissue belonging to
    # the distribution of the control (reference) tissue intensities.
    if (is.crossTissueCase) {
        # hypothesis testing for intensities of test vs reference intensities ##

        # lower tail - coldspot
        pvalsLwrIntensity <- .intensHTest(reference, sppMoi, pvalCorrection, TRUE)
        # upper tail - hotspot
        pvalsUprIntensity <- .intensHTest(reference, sppMoi, pvalCorrection, FALSE)

        if (diagPlots) {
            print(.ecdfPlot(reference, sppMoi))
            print(.bvPlot(reference, sppMoi))
        }
    }

    # hotspot

    hotspotIm <- spatstat.geom::eval.im(rhoMoi * (pvalsUprSpatial <= pvalThreshold))

    if (is.crossTissueCase) { # points of sppMoi that are not drawn from the distribution of reference
        hotspotIm <- spatstat.geom::eval.im(hotspotIm * (pvalsUprIntensity <= pvalThreshold))
    }

    # filter out points lying outside the computed hotspot
    tmpIm <- hotspotIm
    tmpIm$v[which(tmpIm$v == 0, arr.ind = TRUE)] <- NA # manually set zero pixels to NA to remove them from mask
    hotspotMask <- spatstat.geom::as.owin(tmpIm)

    hotspotpp <- spatstat.geom::ppp(
        x = sppMoi$x,
        y = sppMoi$y,
        window = spatstat.geom::as.polygonal(hotspotMask),
        marks = sppMoi$marks,
        checkdup = FALSE
    )

    hotspotpp <- analytePointPattern(
        spp = hotspotpp, mzVals = sppMoi$metaData$mzVals,
        metaData = as.list(sppMoi$metaData)
    ) # only for conformity with S3 class

    # coldspot

    coldspotIm <- spatstat.geom::eval.im(rhoMoi * (pvalsLwrSpatial <= pvalThreshold))

    if (is.crossTissueCase) { # points of sppMoi that are not drawn from the distribution of reference
        coldspotIm <- spatstat.geom::eval.im(coldspotIm * (pvalsLwrIntensity <= pvalThreshold))
    }

    # filter out points lying outside the computed coldspot
    tmpIm <- coldspotIm
    tmpIm$v[which(tmpIm$v == 0, arr.ind = TRUE)] <- NA # manually set zero pixels to NA to remove them from mask
    coldspotMask <- spatstat.geom::as.owin(tmpIm)

    coldspotpp <- spatstat.geom::ppp(
        x = sppMoi$x,
        y = sppMoi$y,
        window = spatstat.geom::as.polygonal(coldspotMask),
        marks = sppMoi$marks,
        checkdup = FALSE
    )

    coldspotpp <- analytePointPattern(
        spp = coldspotpp, mzVals = sppMoi$metaData$mzVals,
        metaData = as.list(sppMoi$metaData)
    ) # only for conformity with S3 class

    return(molProbMap(
        bw = bw, # fixed or selected Gaussian bandwidth
        sppMoi = sppMoi, # the input spp with intensiteis sqrt-transfomed if sqrtTransform = TRUE
        csrMoi = csrMoi, # the created CSR model of the input spp
        rhoMoi = rhoMoi, # density image of the input point pattern
        rhoCsr = rhoCsr, # density image of the computed csrMoi pattern
        hotspotpp = hotspotpp, # the remaining points which lie within the hotspot mask
        hotspotIm = hotspotIm, # the hotspot image
        hotspotMask = hotspotMask, # the hotspot mask of type owin.mask
        coldspotpp = coldspotpp, # the remaining points which lie within the coldspot mask
        coldspotIm = coldspotIm, # the coldspot image
        coldspotMask = coldspotMask # the coldspot mask of type owin.mask
    ))
}

# Randomize locations inside the tissue and sample intensity marks for the null
# model. The optional reference branch retains its original sampling policy.
.createCSR <- function(sppMoi, reference = NULL) {
    # sppMoi: The spatial point pattern under investigation.
    # reference: The spatial point pattern of a control (reference) tissue. -> Depricated

    if (is.null(reference)) {
        csrMoi <- spatstat.random::rpoint(n = sppMoi$n, win = sppMoi$window)

        csrMoi$marks <- data.frame(intensity = sample(sppMoi$marks$intensity))

        csrMoi <- analytePointPattern(
            spp = csrMoi, mzVals = sppMoi$metaData$mzVals,
            metaData = as.list(sppMoi$metaData)
        )

        return(csrMoi)
    } else {
        csrMoi <- spatstat.random::rpoint(n = sppMoi$n, win = sppMoi$window)

        if (reference$n >= csrMoi$n) {
            csrMoi$marks <- data.frame(intensity = sample(reference$marks$intensity,
                size = csrMoi$n,
                replace = FALSE
            ))
        } else {
            csrMoi$marks <- data.frame(intensity = sample(reference$marks$intensity,
                size = csrMoi$n,
                replace = TRUE
            ))
        }

        csrMoi <- analytePointPattern(
            spp = csrMoi, mzVals = sppMoi$metaData$mzVals,
            metaData = as.list(sppMoi$metaData)
        )
        return(csrMoi)
    }
}

# computes the spatial density function rho
.rho <- function(spp, sigma) {
    # spp: a spatial point pattern
    # sigma: bw for the KDE

    # extract weights - intensities
    w <- spp$marks$intensity

    # create a spatial window
    win <- spatstat.geom::as.mask(spp$window,
        dimyx = c(
            diff(spp$window$yrange),
            diff(spp$window$xrange)
        )
    )

    # create a density map for spp
    sppRho <- spatstat.explore::density.ppp(
        x = spp, sigma = sigma,
        weights = w,
        W = win, positive = TRUE
    )

    # Normalize the rasterized density by its summed pixel values.
    sppRho <- sppRho / sum(sppRho)

    return(sppRho)
}

# Evaluate the selected Gaussian null tail and adjust p-values over tissue pixels.
.spatialHTest <- function(rhoCsr, rhoMoi, pvalCorrection, lower.tail) {
    # Performs hypothesis testing for each intensity in rhoMoi (probability
    # of it being drawn from the distribution of rhoCsr)
    #
    # rhoCSR: the spatial density function of the csr spp
    # rhoMOI: the spatial density function of the MOI spp
    # pvalCorrection: the p-value correction method as in p.adjust.
    # lower.tail: logical, lower or upper tail?
    #
    # returns an image whose intensities are probabilities.

    # null hypothesis
    mucsrMoi <- mean(rhoCsr, na.rm = TRUE)
    sigmacsrMoi <- sd(rhoCsr, na.rm = TRUE)

    # convert to data.frame
    rhoMoidf <- spatstat.geom::as.data.frame.im(x = rhoMoi)
    pvals <- rhoMoidf

    # generate p-values - lower tail or upper tail
    pvals$value <- pnorm(rhoMoidf$value, mean = mucsrMoi, sd = sigmacsrMoi, lower.tail = lower.tail)

    # correction
    pvals$value <- p.adjust(p = pvals$value, method = pvalCorrection)

    # convert back to image
    pvals <- spatstat.geom::as.im.data.frame(pvals)

    return(pvals)
}

# Evaluate reference-intensity eCDF tails independently of the spatial null test.
.intensHTest <- function(sppRef, sppTest, pvalCorrection, lower.tail) {
    # Performs hypothesis testing for each intensity in imTest (probability
    # of it being drawn from the distribution of imRef) based on eCDF. This
    # only performed when control (reference) tissue is available.
    #
    # sppRef: the image created of the reference tissue sppMoi.
    # sppTest: the image created of the test tissue sppMoi.
    # pvalCorrection: the p-value correction method as in p.adjust.
    # lower.tail: logical, lower or upper tail?
    #
    # returns an image whose intensities are probabilities.

    # convert to data.frame
    dfRef <- spatstat.geom::as.data.frame.im(spp2im(sppRef, rescale = FALSE, zero.rm = TRUE))
    dfTest <- spatstat.geom::as.data.frame.im(spp2im(sppTest, rescale = FALSE, zero.rm = TRUE))
    pvals <- dfTest

    # null hypothesis - reference (control) tissue
    ecdfRef <- ecdf(dfRef$value)

    if (lower.tail) {
        # lower tail - coldspot
        pvals$value <- ecdfRef(dfTest$value)
        pvals$value <- p.adjust(pvals$value, method = pvalCorrection)
    } else {
        # upper tail - hotspot
        pvals$value <- 1 - ecdfRef(dfTest$value)
        pvals$value <- p.adjust(pvals$value, method = pvalCorrection)
    }

    # convert to image
    pvals <- spatstat.geom::as.im.data.frame(pvals)

    return(pvals)
}

# Compare test/reference intensity distributions and annotate the Wilcoxon result.
.bvPlot <- function(sppRef, sppTest) {
    plotlist <- list(
        Test = sppTest$marks$intensity,
        Reference = sppRef$marks$intensity
    )

    r <- range(unlist(plotlist), na.rm = TRUE)
    plotmx <- r[2] + 4 * (diff(r) / 10)
    txtmx <- r[2] + 3 * (diff(r) / 10)
    segmenentmx <- r[2] + 2 * (diff(r) / 10)
    tickmx <- r[2] + 1 * (diff(r) / 10)
    mn <- r[1]

    par(bty = "n", cex.axis = 1.5, cex.lab = 1.5, mar = c(5.1, 5.1, 4.1, 2.1))
    vioplot::vioplot(
        x = plotlist, ylab = "Intensities", main = "Cross-tissue Intensities",
        col = c(spatstat.geom::to.transparent("#FF8C69", 0.5), spatstat.geom::to.transparent("#00FFFF", 0.5)),
        plotCentre = "point", rectCol = "white", colMed = "black",
        areaEqual = F, wex = 1, ylim = c(mn, plotmx)
    )
    # line segments
    segments(x0 = 1, y0 = segmenentmx, x1 = 2, y1 = segmenentmx, col = "black")
    segments(x0 = 1, y0 = segmenentmx, x1 = 1, y1 = tickmx, col = "black")
    segments(x0 = 2, y0 = segmenentmx, x1 = 2, y1 = tickmx, col = "black")

    wt <- wilcox.test(x = plotlist$Test, y = plotlist$Reference)

    text(x = 1.5, y = txtmx, "Mann-Whitney U Test", pos = 3, cex = 1)

    if (wt$p.value < 0.001) {
        text(x = 1.5, y = segmenentmx, "p-value < 0.001", pos = 3, cex = 1)
    } else {
        text(x = 1.5, y = segmenentmx, paste0("p-value = ", round(wt$p.value, 2)), pos = 3, cex = 1)
    }
}

# Overlay empirical intensity distributions for cross-tissue diagnostics.
.ecdfPlot <- function(sppRef, sppTest) {
    plotlist <- list(
        Test = sppTest$marks$intensity,
        Reference = sppRef$marks$intensity
    )

    ecdfTest <- ecdf(plotlist$Test)
    ecdfRef <- ecdf(plotlist$Reference)
    par(bty = "n", cex.axis = 1.5, cex.lab = 1.5, mar = c(5.1, 5.1, 2.1, 2.1))
    plot(ecdfTest,
        xlim = range(unlist(plotlist), na.rm = TRUE),
        ylab = "eCDF", xlab = "Intensity Quantiles", main = "Cross-tissue eCDFs",
        bty = "n", col = "#FF8C69", lwd = "2"
    )
    lines(ecdfRef, col = "#00FFFF", lwd = "2", lty = "dashed")
    legend("topleft",
        legend = c("Test", "Reference"), col = c("#FF8C69", "#00FFFF"),
        lty = c("solid", "dashed"), bty = "n"
    )
}

#' Calculate Gaussian bandwideth - `scott`
#'
#' This function Calculate Gaussian bandwideth based on Scott's rule of thumb.
#' Note that this function is already available in recent \code{spatstat} versions (see \code{?.bw.scott}).
#' This is used internally in `moleculaR::probMap`.
#'
#' @param X 	   A point pattern (object of class \code{ppp}).
#' @param isotropic       Logical value indicating whether to compute a single bandwidth
#' for an isotropic Gaussian kernel (isotropic=TRUE) or separate bandwidths for each
#' coordinate axis (isotropic=FALSE, the default).
#' @param d Optional spatial dimension; inferred from X when omitted.
#' @return
#' A numeric, estimated Gaussian bandwidth.

# the following function is already available in recent spatstat versions.
.bw.scott2 <- function(X, isotropic = FALSE, d = NULL) {
    if (is.null(d)) {
        d <- spatstat.geom::spatdim(X)
    } else {
        spatstat.utils::check.1.integer(d)
    }
    nX <- spatstat.geom::npoints(X)
    cX <- spatstat.geom::coords(X, spatial = TRUE, temporal = FALSE, local = FALSE)
    sdX <- apply(cX, 2, sd)
    if (isotropic) {
        # Geometric mean of coordinate-wise standard deviations.
        sdX <- exp(mean(log(pmax(sdX, .Machine$double.eps))))
    }
    b <- sdX * nX^(-1 / (d + 4))
    names(b) <- if (isotropic) {
        "sigma"
    } else {
        paste0("sigma.", colnames(cX))
    }
    return(b)
}

# Use the isotropic Scott bandwidth while retaining the established implementation.
.bw.scott.iso2 <- function(X) {
    .bw.scott2(X, isotropic = TRUE)
}

#' Apply erosion to an spp
#'
#' This function is equivalent to `spatstat.geom::erosion` but applied to the `spp`
#' object and retains its attributes
#'
#' @param spp 	   A spatial point pattern (object of class \code{spp}).
#' @return
#' Another `spp` object with its window eroded on the edges with a fixed r = 0.5
#' length units (pixels).
#'
.erosion <- function(spp) {
    if (!("analytePointPattern" %in% class(spp))) {
        stop(".erosion: spp must be of 'analytePointPattern' and 'ppp' class. \n")
    }
    erodedWin <- spatstat.geom::erosion(w = spp$window, r = 0.5)
    spp <- analytePointPattern(
        x = spp$x, y = spp$y, intensity = spp$marks$intensity,
        win = erodedWin, mzVals = spp$metaData$mzVals, metaData = as.list(spp$metaData)
    )
    return(spp)
}
