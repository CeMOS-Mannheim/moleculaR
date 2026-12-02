# Observe backing files without reading the spectra or hashing complete binaries.
# In-memory objects have no files. Cached data require immutable backing files.
.msiBackingState <- function(x) {
    arrays <- ProtGenerics::spectraData(x)
    paths <- unique(unlist(lapply(seq_along(arrays), function(i) {
        a <- arrays[[i]]
        if (methods::is(a, "matter")) {
            as.character(matter::path(a))
        } else {
            character()
        }
    }), use.names = FALSE))
    paths <- sort(normalizePath(paths, winslash = "/", mustWork = TRUE))
    info <- file.info(paths)
    data.frame(path = paths, size = info$size, mtime = as.numeric(info$mtime))
}

# Stream derived per-spectrum axes and intensities without a global mass union.
# transform must be deterministic: the first pass determines output lengths.
.msiRewriteSpectra <- function(x, transform, outfile, label, details) {
    .msiCheckProcessing(x)
    arrays <- ProtGenerics::spectraData(x)
    if (length(arrays) > if (methods::is(x, "MSImagingArrays")) {
        2L
    } else {
        1L
    }) {
        stop("Transforming additional spectral measurement arrays requires an explicit Cardinal workflow.")
    }
    if (is.null(outfile)) {
        outfile <- tempfile("moleculaR-derived-")
    }
    if (!is.character(outfile) || length(outfile) != 1L || is.na(outfile) ||
        !nzchar(outfile) || !dir.exists(dirname(outfile))) {
        stop("outfile must be a new backing-file prefix in an existing directory.")
    }
    paths <- paste0(outfile, c(".mz.bin", ".intensity.bin"))
    if (any(file.exists(c(outfile, paths)))) {
        stop("Derived output already exists; choose a new outfile.")
    }
    # The first pass counts output lengths, so backing files need no growing union.
    n <- .msiNumberOfPixels(x)
    sizes <- vapply(seq_len(n), function(pixel) {
        spectrum <- .msiSpectrumVectors(x, pixel)
        .msiValidateMasses(spectrum$mz)
        .msiValidateIntensities(spectrum$intensity, spectrum$mz)
        length(transform(spectrum, pixel)$mz)
    }, integer(1))
    # Retire incomplete output if allocation, transformation or validation fails.
    complete <- FALSE
    on.exit(if (!complete) {
        unlink(paths)
    }, add = TRUE)
    masses <- matter::matter_list(
        data = NULL, path = paths[1], type = "double",
        lengths = sizes, readonly = FALSE
    )
    signals <- matter::matter_list(
        data = NULL, path = paths[2], type = "double",
        lengths = sizes, readonly = FALSE
    )
    # The second pass writes one transformed spectrum at a time.
    for (pixel in seq_len(n)) {
        value <- transform(.msiSpectrumVectors(x, pixel), pixel)
        .msiValidateMasses(value$mz)
        .msiValidateIntensities(value$intensity, value$mz)
        if (length(value$mz) != sizes[pixel]) {
            stop("Derived spectrum length changed between passes.")
        }
        masses[[pixel]] <- value$mz
        signals[[pixel]] <- value$intensity
    }
    metadata <- S4Vectors::metadata(x)
    if (methods::is(x, "MSImagingExperiment")) {
        metadata$moleculaRSourceFeatures <- Cardinal::featureData(x)
    }
    result <- Cardinal::MSImagingArrays(
        spectraData = list(mz = masses, intensity = signals),
        pixelData = Cardinal::pixelData(x), experimentData = Cardinal::experimentData(x),
        centroided = ProtGenerics::centroided(x), continuous = FALSE, metadata = metadata
    )
    ProtGenerics::processingData(result) <- ProtGenerics::processingData(x)
    result <- .msiRecordProcessing(result, label, details)
    complete <- TRUE
    result
}
