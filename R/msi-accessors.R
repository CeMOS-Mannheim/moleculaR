# Internal Cardinal metadata access
#
# Cardinal remains the authoritative owner of spectra, coordinates, and runs.
# These helpers read small pixel-metadata tables; they never fetch a complete
# intensity matrix or reconstruct a global mass axis.

# Recognize both supported native representations without introducing a wrapper.
.msiIsObject <- function(x) {
    methods::is(x, "MSImagingArrays") || methods::is(x, "MSImagingExperiment")
}

# Return x/y in acquisition order. Row names are incidental import identifiers,
# not pixel indices. A changing z coordinate describes a volume, which must be
# reduced to one plane before using moleculaR's two-dimensional spatial methods.
.msiCoordinates <- function(x) {
    coordinates <- as.data.frame(Cardinal::coord(x))

    if (!all(c("x", "y") %in% names(coordinates))) {
        stop("MSI coordinates must contain x and y columns.")
    }

    if ("z" %in% names(coordinates) && (any(!is.finite(coordinates$z)) || length(unique(coordinates$z)) >
        1L)) {
        stop("Select a single spatial z plane before two-dimensional analysis.")
    }

    coordinates <- coordinates[, c("x", "y"), drop = FALSE]
    rownames(coordinates) <- NULL

    coordinates
}

# Use character labels so callers do not depend on factor levels left over
# after run selection. Each returned entry still corresponds to the same pixel.
.msiRun <- function(x) {
    as.character(Cardinal::run(x))
}

# Metadata determine the number of acquired pixels, including analyte zeros.
.msiNumberOfPixels <- function(x) {
    nrow(Cardinal::pixelData(x))
}

# Select pixels and their spectra together, preserving the requested order.
# Arrays have one index; experiments have feature rows and pixel columns.
# Cardinal 3.14.0's subsetPixels() does not handle that array distinction.
.msiSelectPixels <- function(x, pixels) {
    if (!.msiIsObject(x)) {
        stop("Expected a Cardinal MSI object.")
    }

    n <- .msiNumberOfPixels(x)

    if (is.logical(pixels)) {
        if (length(pixels) != n || anyNA(pixels)) {
            stop("Logical pixel selection must have one non-missing entry per pixel.")
        }

        pixels <- which(pixels)
    }

    if (!is.numeric(pixels) || !length(pixels) || any(!is.finite(pixels)) || any(pixels !=
        as.integer(pixels)) || any(pixels < 1 | pixels > n) || anyDuplicated(pixels)) {
        stop("Select at least one unique valid pixel index.")
    }

    if (methods::is(x, "MSImagingArrays")) {
        return(x[pixels])
    }

    x[, pixels, drop = FALSE]
}

# Retrieve only one pixel's mass/intensity vectors from either Cardinal layout.
.msiSpectrumVectors <- function(x, pixel) {
    if (methods::is(x, "MSImagingArrays")) {
        list(
            mz = as.numeric(Cardinal::mz(x)[[pixel]]),
            intensity = as.numeric(Cardinal::intensity(x)[[pixel]])
        )
    } else {
        list(
            mz = as.numeric(Cardinal::mz(x)),
            intensity = as.numeric(Cardinal::intensity(x)[, pixel])
        )
    }
}
