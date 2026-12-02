# Shared native preprocessing utilities. No global spectral conversion occurs.

# Require an explicit, completed Cardinal processing queue before reading signal.
.msiCheckProcessing <- function(x) {
    .msiValidate(x)
    if (length(ProtGenerics::processingData(x))) {
        stop("Run Cardinal::process() to execute queued preprocessing first.")
    }
    invisible(x)
}

# Reference medians and frequencies need feature rows across pixels. Bound their
# dense workspace by Cardinal's byte setting, or a 16 MiB target, not all rows.
# A selected pixel count can size ROI blocks without subsetting the full matrix.
.msiFeatureBlocks <- function(x, featureChunkSize = NULL, nPixels = .msiNumberOfPixels(x)) {
    n <- length(Cardinal::mz(x))
    if (is.null(featureChunkSize)) {
        budget <- Cardinal::getCardinalChunksize()
        if (!inherits(budget, "size_bytes") || length(budget) != 1L ||
            !is.finite(budget) || budget <= 0) {
            budget <- 16 * 1024^2
        }
        budget <- as.numeric(budget)
        featureChunkSize <- max(1, floor(budget / (8 * nPixels)))
    }
    if (!is.numeric(featureChunkSize) || length(featureChunkSize) != 1L ||
        !is.finite(featureChunkSize) || featureChunkSize < 1 ||
        featureChunkSize != floor(featureChunkSize)) {
        stop("featureChunkSize must be a positive integer number of feature rows.")
    }
    if (!n) {
        return(list())
    }
    starts <- seq.int(1, n, by = featureChunkSize)
    lapply(starts, function(start) {
        seq.int(start, min(n, start + featureChunkSize - 1))
    })
}

# Append completed work to Cardinal's history without queuing a new operation.
.msiRecordProcessing <- function(x, label, details) {
    processing <- ProtGenerics::processingData(x)
    attr(processing, "processed") <- c(
        attr(processing, "processed"),
        setNames(list(details), label)
    )
    ProtGenerics::processingData(x) <- processing
    methods::validObject(x)
    x
}
