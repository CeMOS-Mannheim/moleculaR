#' analytePointPattern Class Constructor
#'
#' Extend a spatstat 'ppp' with intensity marks and analyte metadata. Use this
#' public constructor to bring externally derived point patterns into moleculaR,
#' or use \code{\link{ionImage2spp}} for numeric ion images.
#'
#' @param spp A spatial point pattern of type 'ppp' whose marks are a data.frame
#' containing an intensity column. The constructor supplies a new idx column.
#' @param x,y,intensity,win optional, either these arguments or 'spp' have to be supplied.
#' @param mzVals Positive analyte masses or a descriptive label for image data.
#' @param metaData a named list having additional attributes describing the individual masses in `mzVals`.
#'
#' @details `mzVals` and `metaData` are combined into a data.frame which becomes a class slot `metaData`.
#' This contains the `mzVals` and possible other meta data with each row having a unique identifier `idx`
#' which then link `metaData` with `spp$marks`.
#'
#' @return
#' An S3 object of type 'ppp' and 'analytePointPattern' with the following entries \cr
#' \itemize{
#'   \item regular `ppp` entries: see `spatstat` documentation for `ppp` class.
#'   \item metaData: A data frame with meta data describing the points in `spp$marks`.
#' }
#'
#' @export
#'
#'

analytePointPattern <- function(spp = NA, x = NA, y = NA, win = NA, intensity = NA, mzVals, metaData = list()) {
    # Accept either an existing marked pattern or explicit coordinates and marks.
    if (all(identical(spp, NA), any(is.na(x), is.na(y), is.na(intensity), is.na(win)))) {
        stop("either 'spp' or 'x,y,intensity,win' must be supplied. \n")
    }

    if (!is.list(metaData)) {
        stop("metaData must be a named list. \n")
    }

    if (length(mzVals) < 1) {
        stop("mzVals must be a numeric vector with at least one element. \n")
    }

    # One identifier links point marks to analyte metadata without repeating it.
    # Retain the established time/random identifier and its random draw order.
    idx <- as.numeric(Sys.time()) - prod(sample(seq(1, 99), 3))

    if (identical(spp, NA)) {
        spp <- spatstat.geom::ppp(
            x = x, y = y,
            marks = data.frame(idx = rep(idx, length(intensity)), intensity = intensity),
            window = win, checkdup = FALSE, drop = FALSE
        )
    } else {
        if (class(spp) != "ppp") {
            stop("slot 'spp' must be of type 'ppp' \n")
        }

        if (class(spp$marks) != "data.frame") {
            stop("marks of 'spp' must contain a data.frame of at least one column named 'intensity'.\n")
        }

        if (!("intensity" %in% colnames(spp$marks))) {
            stop("marks of 'spp' must contain a data.frame of at least one column named 'intensity'.\n")
        }

        spp$marks <- data.frame(idx = rep(idx, length(spp$marks$intensity)), intensity = spp$marks$intensity)
    }

    # remove rejected points
    spp <- spatstat.geom::as.ppp(spp)

    # Metadata rows and intensity marks share the identifier created above.
    mtdt <- list(idx = idx, mzVals = mzVals)

    spp$metaData <- as.data.frame(c(mtdt, metaData),
        stringsAsFactors = FALSE
    )

    class(spp) <- c(class(spp), "analytePointPattern")

    return(spp)
}

# Preserve the historical empty ppp result and the caller's tissue window.
.emptyAnalytePointPattern <- function(spwin) {
    return(spatstat.geom::ppp(
        x = integer(0),
        y = integer(0),
        marks = data.frame(idx = integer(0), intensity = numeric(0)),
        window = spwin,
        checkdup = FALSE,
        drop = FALSE
    ))
}
