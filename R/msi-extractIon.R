# Cardinal calls this worker once per spectrum. Return one finite number,
# including zero for an empty interval, so the result retains pixel order.
.msiAggregateIon <- function(intensity, mz, m, fwhm, method, tolerance) {
    .msiValidateMasses(mz)

    if (!is.numeric(intensity) || length(intensity) != length(mz) || any(!is.finite(intensity)) ||
        any(intensity < 0)) {
        stop("Retrieved intensities must be finite, non-negative, and match the m/z values.")
    }

    # Endpoints are inclusive. Unlike the legacy nearest-index interval, this
    # never extends the window to include a peak outside the numerical bound.
    selected <- which(abs(mz - m) <= tolerance)

    if (!length(selected)) {
        return(0)
    }

    values <- intensity[selected]

    # For arrays, the denominator of mean is the observed peak count. Shared
    # experiments supply every selected feature, including zero-filled gaps.
    value <- switch(method,
        Gaussian = sum(values * gaussWeight(mz[selected], m = m, fwhm = fwhm)),
        sum = sum(values),
        mean = mean(values),
        max = max(values)
    )

    if (!is.finite(value)) {
        stop("Aggregated analyte intensity is not finite.")
    }

    value
}

# Extract a numeric vector with exactly one entry per acquired pixel. Cardinal
# manages file access and chunks; only selected feature rows are needed for a
# shared-axis experiment. Individual-axis arrays are visited spectrum by spectrum.
.msiExtractIon <- function(x, m, fwhm, method = "Gaussian") {
    tolerance <- .msiValidateTarget(m, fwhm, method)
    .msiValidate(x, extraction = TRUE)
    n <- .msiNumberOfPixels(x)

    if (methods::is(x, "MSImagingExperiment")) {
        mz <- Cardinal::mz(x)
        .msiValidateMasses(mz)
        selected <- which(abs(mz - m) <= tolerance)

        if (!length(selected)) {
            return(numeric(n))
        }

        # Features are rows. Only the selected mass rows enter spectral iteration.
        x <- x[selected, , drop = FALSE]
    }

    # Single queries use serial iteration with Cardinal's configured chunks.
    # Batch searches provide a shared pass and optional parallel execution.
    values <- Cardinal::spectrapply(
        x,
        FUN = .msiAggregateIon,
        index = "mz",
        m = m,
        fwhm = fwhm,
        method = method,
        tolerance = tolerance,
        simplify = TRUE,
        verbose = FALSE,
        BPPARAM = BiocParallel::SerialParam()
    )

    values <- as.numeric(values)

    if (length(values) != n || any(!is.finite(values))) {
        stop("Cardinal extraction did not return one finite intensity per pixel.")
    }

    values
}
