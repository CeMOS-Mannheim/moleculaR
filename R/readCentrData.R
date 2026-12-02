#' Read centroided MSI data
#'
#' Public convenience alias for [readMsi()]. Both processed and continuous
#' imzML layouts are supported. The return value is now a native Cardinal
#' object; no list of individual spectrum objects is constructed.
#' @param path Path to an imzML file with its matching ibd file.
#' @param verbose Logical; show Cardinal reader progress.
#' @param ... Additional arguments to [readMsi()], including memory and run.
#' @return A file-backed Cardinal MSI object by default. Import does not guess
#'   centroid status or peak-pick profile data.
#' @export
readCentrData <- function(path, verbose = FALSE, ...) {
    readMsi(path, verbose = verbose, ...)
}
