#' sparseIntensityMatrix Class Constructor
#'
#' An S3 class to hold mass spectrometry imaging (MSI) intensity data in a sparse representation ('Matrix::dgCMatrix' class)
#' with additional metadata for explicit interchange with other workflows.
#' Native extraction and probability mapping use Cardinal objects directly.
#'
#' @param spmat A sparse matrix of type 'Matrix::dgCMatrix' holding MSI intensity data.
#' @param mzAxis A numeric, the overall m/z axis for the experiment.
#' @param coordinates  A two-column data.frame, the coordinates of the spectra which are stored
#' in rows of 'spmat'.
#'
#' @return
#' An S3 object 'sparseIntensityMatrix' with the following entries \cr
#' \itemize{
#'   \item spmat: A sparse matrix of type 'Matrix::dgCMatrix' holding MSI intensity data.
#'   \item mzAxis: A numeric, the overall m/z axis for the experiment.
#'   \item coordinates: A two-column data.frame, the coordinates of the spectra which are stored in rows of 'spmat'.
#' }
#'
#' @export
#'

sparseIntensityMatrix <- function(spmat, mzAxis, coordinates) {
    # definition
    obj <- list(spmat = spmat, mzAxis = mzAxis, coordinates = coordinates)

    # integrity checks
    if (class(obj$spmat) != "dgCMatrix") {
        stop("slot 'spmat' must be of type 'Matrix::dgCMatrix' \n")
    }

    if (length(obj$mzAxis) != obj$spmat@Dim[2]) {
        stop("'mzAxis' slot length must be equal to the number of columns of the sparse data matrix 'spmat'.\n")
    }

    if (class(obj$coordinates) != "data.frame") {
        stop("slot 'coordinates' must be a data.frame. \n")
    }

    if (ncol(obj$coordinates) != 2) {
        stop("slot 'coordinates' must be a data.frame of two columns. \n")
    }

    if (nrow(obj$coordinates) != obj$spmat@Dim[1]) {
        stop("number of rows of @coordinates must be equal to the number of rows of the sparse matrix.\n")
    }

    class(obj) <- "sparseIntensityMatrix"

    return(obj)
}

#' @export
print.sparseIntensityMatrix <- function(x, ...) {
    obj <- x

    cat("S3 object 'sparseIntensityMatrix' holding sparse intensity data of an MSI dataset. \n")
    cat(
        "spmat: sparse matrix of type 'Matrix::dgCMatrix' with ", nrow(obj$spmat),
        "rows (spectra/pixels) and ", ncol(obj$spmat), "columns (m/z bins) .\n"
    )
    cat("mzAxis: a numeric vector holding the m/z axis = number of columns of spmat.\n")
    cat("coordinates: a 2-column data.frame holding the spectra/pixel coordinates. \n")
}
