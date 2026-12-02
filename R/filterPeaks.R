#' Filter Peaks
#'
#' This function filters out peaks which occur in less than 'minFreq' percent of all pixels.
#'
#' @param x An aligned Cardinal MSImagingExperiment with known centroided status.
#' @param minFreq Numeric between zero and one. Keep features with frequency >= minFreq,
#'   including equality.
#' @param featureChunkSize Native input only: optional number of feature rows
#'   per block. Default targets Cardinal's configured byte budget, or 16 MiB.
#' @details Native frequencies count positive intensities per acquired pixel.
#'   Stored zeros are absent; duplicate shared rows remain separate features.
#'   Counts and frequencies are recomputed in featureData. Coordinates, metadata,
#'   empty feature results and completed processing history are preserved.
#'   Complete existing processing queues with Cardinal::process() first.
#' @return A filtered native Cardinal object, retaining acquired pixels.
#'
#' @export
#' @md
#'
#'
filterPeaks <- function(x, minFreq = 0.01, featureChunkSize = NULL) {
    .msiCheckProcessing(x)
    if (!methods::is(x, "MSImagingExperiment")) {
        stop("Peak-frequency filtering requires an aligned MSImagingExperiment; align arrays explicitly first.")
    }
    if (!isTRUE(ProtGenerics::centroided(x))) {
        stop("Peak-frequency filtering requires known centroided features.")
    }
    if (!is.numeric(minFreq) || length(minFreq) != 1L || !is.finite(minFreq) || minFreq < 0 || minFreq > 1) {
        stop("minFreq must be a finite number in [0, 1].")
    }
    count <- numeric(length(Cardinal::mz(x)))
    for (rows in .msiFeatureBlocks(x, featureChunkSize)) {
        values <- as.matrix(Cardinal::intensity(x)[rows, , drop = FALSE])
        .msiValidateIntensities(values)
        count[rows] <- rowSums(values > 0)
    }
    frequency <- count / .msiNumberOfPixels(x)
    Cardinal::featureData(x)$count <- count
    Cardinal::featureData(x)$freq <- frequency
    keep <- which(frequency >= minFreq)
    result <- x[keep, , drop = FALSE]
    .msiRecordProcessing(
        result, "moleculaR peak frequency filtering",
        list(
            minFreq = minFreq, occurrence = "positive intensity per shared feature row",
            featuresBefore = length(count), featuresAfter = length(keep)
        )
    )
}
