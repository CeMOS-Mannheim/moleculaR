#' Mean Squared Error
#'
#' This function Calculates the mean squared error
#'  between two
#' images of type `im` (see `spatstat` documentation).
#'
#' @param im0    a reference image object of type `im`.
#' @param im1    a second image object of type `im`.
#' @return
#' A numeric, the calculated mean squared error.
#'
#' @export
#'
mse <- function(im0, im1) {
    stopifnot(class(im0) == "im", class(im1) == "im")

    # have to have the same scale
    im0 <- .rescale(im0)
    im1 <- .rescale(im1)

    val <- sum((im0 - im1)^2) / prod(dim(im0))

    return(val)
}
