#' molProbMap Class Constructor
#'
#' Store a molecular probability map and its spatial results. Normally
#' \code{\link{probMap}} creates this object; the public constructor also accepts
#' independently calculated components with the documented spatial classes.
#'
#' @param bw   A numeric, the calculated Gaussian bandwidth
#' @param sppMoi A 'analytePointPattern' object representing a given analyte (metabolite-of-interest).
#' @param csrMoi A 'analytePointPattern' object representing the corresponding CSR model.
#' @param rhoMoi An 'im' object storing the density image of 'sppMoi' after applying KDE.
#' @param rhoCsr An 'im' object storing the density image of 'csrMoi' after applying KDE.
#' @param hotspotpp A 'analytePointPattern' object holding only the points that are located within the hotspot.
#' @param hotspotIm An 'im' object storing the corresponding pixellated image of the 'hotspotpp' slot.
#' @param hotspotMask An 'owin' object storing the corresponding window of the 'hotspotpp' slot.
#' @param coldspotpp A 'analytePointPattern' object holding only the points that are located within the coldspot.
#' @param coldspotIm An 'im' object storing the corresponding pixellated image of the 'coldspotpp' slot.
#' @param coldspotMask An 'owin' object storing the corresponding window of the 'coldspotpp' slot.
#'
#' @return
#' An S3 object of type 'molProbMap'.
#'
#' @export
#'
molProbMap <- function(bw, sppMoi, csrMoi, rhoMoi, rhoCsr, hotspotpp, hotspotIm, hotspotMask, coldspotpp, coldspotIm, coldspotMask) {
    # definition
    obj <- list(
        bw = bw, sppMoi = sppMoi, csrMoi = csrMoi, rhoMoi = rhoMoi, rhoCsr = rhoCsr,
        hotspotpp = hotspotpp, hotspotIm = hotspotIm, hotspotMask = hotspotMask,
        coldspotpp = coldspotpp, coldspotIm = coldspotIm, coldspotMask = coldspotMask
    )

    # integrity checks
    if (!("analytePointPattern" %in% class(obj$sppMoi))) {
        stop("slot 'sppMoi' must be of type 'ppp' and 'analytePointPattern' \n")
    }

    if (!("analytePointPattern" %in% class(obj$csrMoi))) {
        stop("slot 'csrMoi' must be of type 'analytePointPattern' \n")
    }

    if (class(obj$rhoMoi) != "im") {
        stop("slot 'rhoMoi' must be of type 'im' from 'spaststat' \n")
    }

    if (class(obj$rhoCsr) != "im") {
        stop("slot 'rhoCsr' must be of type 'im' from 'spaststat' \n")
    }

    if (!("analytePointPattern" %in% class(obj$hotspotpp))) {
        stop("slot 'hotspotpp' must be of type 'analytePointPattern' \n")
    }

    if (class(obj$hotspotIm) != "im") {
        stop("slot 'hotspotIm' must be of type 'im' from 'spaststat' \n")
    }

    if (class(obj$hotspotMask) != "owin") {
        stop("slot 'hotspotMask' must be of type 'owin' from 'spaststat' \n")
    }

    if (!("analytePointPattern" %in% class(obj$coldspotpp))) {
        stop("slot 'coldspotpp' must be of type 'analytePointPattern' \n")
    }

    if (class(obj$coldspotIm) != "im") {
        stop("slot 'coldspotIm' must be of type 'im' from 'spaststat' \n")
    }

    if (class(obj$coldspotMask) != "owin") {
        stop("slot 'coldspotMask' must be of type 'owin' from 'spaststat' \n")
    }

    class(obj) <- "molProbMap"

    return(obj)
}

#' @export
print.molProbMap <- function(x, ...) {
    obj <- x

    cat("S3 object 'molProbMap' holding molecular probability maps of a given analyte in an MSI dataset. \n ")
}
