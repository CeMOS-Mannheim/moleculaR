#' Normalized cross correlation
#'
#' This function Calculates the normalized cross correlation between two
#' images of type `im` (see `spatstat` documentation).
#'
#' @param im0    a reference image object of type `im`.
#' @param im1    a second image object of type `im`.
#' @return
#' A numeric, the calculated normalized cross correlation
#'
#' @export
#'
ncc <- function(im0, im1) {
    stopifnot(class(im0) == "im", class(im1) == "im")

    # have to have the same scale
    im0 <- .rescale(im0)
    im1 <- .rescale(im1)

    mu0 <- mean(im0)
    mu1 <- mean(im1)

    num <- sum((im0 - mu0) * (im1 - mu1))
    denom <- sqrt(sum((im0 - mu0)^2) * sum((im1 - mu1)^2))

    return(num / denom)
}
