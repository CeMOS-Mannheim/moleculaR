# Validate the experiment without reading its spectral payload. Import accepts
# multiple runs and profile/unknown spectra, allowing explicit preprocessing.
# Extraction additionally requires one spatial domain, a completed processing
# queue, and known centroided status. Never guess or process implicitly here.
.msiValidate <- function(x, extraction = FALSE) {
    if (!.msiIsObject(x)) {
        stop("spData must be a Cardinal MSImagingArrays or MSImagingExperiment object.")
    }

    methods::validObject(x)

    coordinates <- .msiCoordinates(x)
    n <- .msiNumberOfPixels(x)

    if (n < 1L || nrow(coordinates) != n || !all(vapply(coordinates, is.numeric, logical(1))) ||
        any(!is.finite(as.matrix(coordinates)))) {
        stop("MSI coordinates must be finite numeric values for every acquired pixel.")
    }

    runs <- .msiRun(x)

    if (length(runs) != n || anyNA(runs) || any(!nzchar(runs))) {
        stop("Every MSI pixel must have a valid run identifier.")
    }

    # Repeated coordinates across different runs are valid; repetitions within
    # one run cannot identify a unique spatial measurement.
    if (anyDuplicated(data.frame(run = runs, coordinates))) {
        stop("Duplicate pixel coordinates within an MSI run are ambiguous.")
    }

    if (extraction) {
        if (length(unique(runs)) != 1L) {
            stop("Select a single run before extraction; use readMsi(run = ...) or native Cardinal indexing.")
        }

        if (length(ProtGenerics::processingData(x)) > 0L) {
            stop("Run Cardinal::process() to execute queued preprocessing before extraction.")
        }

        if (!isTRUE(ProtGenerics::centroided(x))) {
            stop("Extraction requires known centroided spectra; explicitly peak-pick profile data first.")
        }
    }

    invisible(x)
}

# Validate one query and return its absolute mass tolerance, in Da. Keeping this
# conversion in one place ensures extraction and annotation matching agree.
.msiValidateTarget <- function(m, fwhm, method) {
    for (name in c("m", "fwhm")) {
        value <- get(name)
        if (!is.numeric(value) || length(value) != 1L || !is.finite(value) || value <= 0) {
            stop(name, " must be a single positive finite number.")
        }
    }

    if (!is.character(method) || length(method) != 1L || is.na(method) || !method %in% c(
        "Gaussian",
        "sum", "mean", "max"
    )) {
        stop("wMethod must be one of Gaussian, sum, mean, max.")
    }

    # FWHM = 2 * sqrt(2 * log(2)) * sigma; search three sigma on each side.
    tolerance <- 3 * (fwhm / (2 * sqrt(2 * log(2))))

    if (!is.finite(tolerance) || tolerance <= 0) {
        stop("fwhm produces an invalid search tolerance.")
    }

    tolerance
}

# Empty spectra are valid. Duplicate and unsorted measured masses are also
# valid: the extraction rule evaluates each observation, without alignment.
.msiValidateMasses <- function(mz) {
    if (!is.numeric(mz) || any(!is.finite(mz)) || any(mz <= 0)) {
        stop("Measured m/z values must be positive finite numbers.")
    }

    invisible(mz)
}

# Return the original index of the nearest verified mass within tolerance.
# which.min() breaks ties by input order. The public NA sentinel and an empty
# annotation vector both mean that there is no confirmation for the target.
.msiNearestMass <- function(m, masses, tolerance) {
    if (length(masses) == 1L && is.atomic(masses) && is.na(masses)) {
        return(NA_integer_)
    }

    .msiValidateMasses(masses)

    if (!length(masses)) {
        return(NA_integer_)
    }

    distances <- abs(masses - m)
    nearest <- which.min(distances)

    if (distances[nearest] <= tolerance) {
        return(nearest)
    }

    NA_integer_
}

# Validate and store a numeric profile; interpolation needs a strictly increasing axis.
.numericSpectrum <- function(mz, intensity) {
    if (!is.numeric(mz) || !is.numeric(intensity) || !is.null(dim(mz)) || !is.null(dim(intensity)) || !length(mz) ||
        length(mz) != length(intensity) || any(!is.finite(mz)) || any(mz <= 0) ||
        any(!is.finite(intensity)) || any(intensity < 0)) {
        stop("A profile requires equal non-empty numeric mz/intensity vectors with positive finite masses and finite non-negative intensities.")
    }
    if (is.unsorted(mz, strictly = TRUE)) {
        stop("Profile m/z values must be strictly increasing, without duplicates.")
    }
    structure(list(mz = as.numeric(mz), intensity = as.numeric(intensity)),
        class = "moleculaRSpectrum"
    )
}

# Check retrieved or transformed signal without changing its storage or values.
.msiValidateIntensities <- function(intensity, mz = NULL) {
    if (!is.numeric(intensity) || any(!is.finite(intensity)) || any(intensity < 0) ||
        (!is.null(mz) && length(intensity) != length(mz))) {
        stop("Retrieved intensities must be finite, non-negative, and match the m/z values.")
    }
    invisible(intensity)
}
