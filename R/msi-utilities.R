# Stream derived per-spectrum axes and intensities without a global mass union.
# transform must be deterministic: the first pass determines output lengths.
.msiRewriteSpectra <- function(x, transform, outfile, label, details) {
    .msiCheckProcessing(x)
    arrays <- ProtGenerics::spectraData(x)
    if (length(arrays) > if (methods::is(x, "MSImagingArrays")) 2L else 1L) {
        stop("Transforming additional spectral measurement arrays requires an explicit Cardinal workflow.")
    }
    if (is.null(outfile)) outfile <- tempfile("moleculaR-derived-")
    if (!is.character(outfile) || length(outfile) != 1L || is.na(outfile) ||
        !nzchar(outfile) || !dir.exists(dirname(outfile))) {
        stop("outfile must be a new backing-file prefix in an existing directory.")
    }
    paths <- paste0(outfile, c(".mz.bin", ".intensity.bin"))
    if (any(file.exists(c(outfile, paths)))) stop("Derived output already exists; choose a new outfile.")
    n <- .msiNumberOfPixels(x)
    sizes <- vapply(seq_len(n), function(pixel) {
        spectrum <- .msiSpectrumVectors(x, pixel)
        .msiValidateMasses(spectrum$mz)
        .msiValidateIntensities(spectrum$intensity, spectrum$mz)
        length(transform(spectrum, pixel)$mz)
    }, integer(1))
    complete <- FALSE
    on.exit(if (!complete) unlink(paths), add = TRUE)
    masses <- matter::matter_list(data = NULL, path = paths[1], type = "double",
                                  lengths = sizes, readonly = FALSE)
    signals <- matter::matter_list(data = NULL, path = paths[2], type = "double",
                                   lengths = sizes, readonly = FALSE)
    for (pixel in seq_len(n)) {
        value <- transform(.msiSpectrumVectors(x, pixel), pixel)
        .msiValidateMasses(value$mz)
        .msiValidateIntensities(value$intensity, value$mz)
        if (length(value$mz) != sizes[pixel]) stop("Derived spectrum length changed between passes.")
        masses[[pixel]] <- value$mz
        signals[[pixel]] <- value$intensity
    }
    metadata <- S4Vectors::metadata(x)
    if (methods::is(x, "MSImagingExperiment")) {
        metadata$moleculaRSourceFeatures <- Cardinal::featureData(x)
    }
    result <- Cardinal::MSImagingArrays(spectraData = list(mz = masses, intensity = signals),
        pixelData = Cardinal::pixelData(x), experimentData = Cardinal::experimentData(x),
        centroided = ProtGenerics::centroided(x), continuous = FALSE, metadata = metadata)
    ProtGenerics::processingData(result) <- ProtGenerics::processingData(x)
    result <- .msiRecordProcessing(result, label, details)
    complete <- TRUE
    result
}

#' Retain selected mass windows in an MSI experiment
#'
#' Keep all measured observations inside FWHM-dependent windows without
#' aligning spectra. This utility also works outside probability mapping.
#' @param x A centroided Cardinal MSI object with completed processing.
#' @param mzKeep Positive target masses; an empty vector retains no features.
#' @param fwhmObj A fitted or approximate [fwhm()] model.
#' @param searchFactor Number of Gaussian standard deviations on either side.
#' @param outfile Optional new backing-file prefix. Two files, with suffixes
#'   .mz.bin and .intensity.bin, must persist while the result is in use.
#' @return File-backed MSImagingArrays preserving all acquired pixels and
#'   their metadata. Boundaries are inclusive; no nearest-peak rounding occurs.
#' @seealso [normalizeIntensity()], [filterPeaks()], [superimposeNoise()]
#' @export
shrinkData <- function(x, mzKeep, fwhmObj, searchFactor = 3, outfile = NULL) {
    .msiCheckProcessing(x)
    if (!isTRUE(ProtGenerics::centroided(x))) stop("shrinkData requires known centroided spectra.")
    .msiValidateMasses(mzKeep)
    if (!inherits(fwhmObj, "fwhm")) stop("fwhmObj must be an fwhm model.")
    if (!is.numeric(searchFactor) || length(searchFactor) != 1L ||
        !is.finite(searchFactor) || searchFactor <= 0) stop("searchFactor must be positive and finite.")
    widths <- getFwhm(fwhmObj, mzKeep)
    queries <- .msiBatchQueries(mzKeep, widths, "sum")
    tolerance <- queries$tolerance * searchFactor / 3
    transform <- function(spectrum, pixel) {
        keep <- rep(FALSE, length(spectrum$mz))
        for (i in seq_along(queries$mz)) {
            keep <- keep | abs(spectrum$mz - queries$mz[i]) <= tolerance[i]
        }
        list(mz = spectrum$mz[keep], intensity = spectrum$intensity[keep])
    }
    .msiRewriteSpectra(x, transform, outfile, "moleculaR mass window selection",
        list(mzKeep = mzKeep, fwhm = widths, searchFactor = searchFactor,
             rule = "inclusive mass intervals; all observations"))
}

#' @rdname shrinkData
#' @export
.shrinkData <- function(x, mzKeep, fwhmObj, searchFactor = 3, outfile = NULL) {
    shrinkData(x, mzKeep, fwhmObj, searchFactor, outfile)
}

#' Read the native example dataset
#'
#' A reduced centroided 32-by-32 glioblastoma crop for import, extraction,
#' plotting and probability maps. It cannot provide measured peak widths.
#' @param memory Logical; load spectra into memory instead of using file backing.
#' @return A list with msData (native Cardinal), fwhmObj (default FTICR), mtspc
#'   (annotations), sldb (lipid metadata), and provenance. Packaged input files
#'   remain the source of file-backed spectra; no working-directory files are made.
#' @examples
#' example <- readExampleData()
#' analyte <- searchAnalyte(788.5447, getFwhm(example$fwhmObj, 788.5447), example$msData)
#' @export
readExampleData <- function(memory = FALSE) {
    directory <- system.file("extdata", "shiny-example", package = "moleculaR", mustWork = TRUE)
    list(msData = readMsi(file.path(directory, "example.imzML"), memory = memory, verbose = FALSE),
         fwhmObj = useDefaultFwhm(),
         mtspc = utils::read.csv(file.path(directory, "annotations.csv")),
         sldb = readRDS(file.path(directory, "lipids.rds")),
         provenance = readRDS(file.path(directory, "provenance.rds")))
}
