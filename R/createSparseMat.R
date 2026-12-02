#' Export aligned Cardinal intensities as a sparse matrix
#'
#' Explicit interchange utility for workflows needing a pixel-by-feature
#' Matrix matrix. Probability mapping uses Cardinal objects directly.
#' @param x An aligned Cardinal MSImagingExperiment with completed processing.
#'   Align or bin MSImagingArrays explicitly with Cardinal first.
#' @param featureChunkSize Optional feature rows per block; see [filterPeaks()].
#' @return A [sparseIntensityMatrix()] containing a dgCMatrix, the measured
#'   shared mass axis and acquisition-order coordinates. Output memory grows
#'   with all nonzero spectral values; this is an opt-in whole-data export.
#' @export
createSparseMat <- function(x, featureChunkSize = NULL) {
    .msiCheckProcessing(x)
    if (!methods::is(x, "MSImagingExperiment")) {
        stop("createSparseMat requires an aligned MSImagingExperiment; align arrays explicitly first.")
    }
    axis <- Cardinal::mz(x)
    .msiValidateMasses(axis)
    blocks <- .msiFeatureBlocks(x, featureChunkSize)
    rows <- columns <- signals <- vector("list", length(blocks))
    for (k in seq_along(blocks)) {
        block <- as.matrix(Cardinal::intensity(x)[blocks[[k]], , drop = FALSE])
        .msiValidateIntensities(block)
        indices <- which(block > 0, arr.ind = TRUE)
        # Cardinal is feature-by-pixel; the interchange matrix is pixel-by-feature.
        rows[[k]] <- indices[, 2]
        columns[[k]] <- blocks[[k]][indices[, 1]]
        signals[[k]] <- block[indices]
    }
    matrix <- Matrix::sparseMatrix(
        i = as.integer(unlist(rows)),
        j = as.integer(unlist(columns)), x = as.numeric(unlist(signals)),
        dims = c(.msiNumberOfPixels(x), length(axis))
    )
    sparseIntensityMatrix(matrix, axis, .msiCoordinates(x))
}
