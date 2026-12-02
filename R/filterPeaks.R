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
    .filterCardinalPeaks(x, minFreq, featureChunkSize)
}
