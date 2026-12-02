#' Add simulated spectral noise to MSI data
#'
#' Public simulation utility supporting both Cardinal MSI representations.
#' Reference signals are per-pixel sums in inclusive FWHM windows. Noise is
#' added at exact theoretical masses; interference uses an explicit offset.
#' @param x A known-centroided Cardinal MSI object with completed processing.
#' @param spData Alternative name for x. Supply exactly one of these arguments.
#' @param method Gaussian, Poisson, intensityArtifacts, or interference.
#' @param mz Positive target masses, without duplicates.
#' @param fwhm Positive FWHM values paired with mz.
#' @param noiseFactor Non-negative multiplier for Gaussian SD or Poisson mean.
#' @param searchFactor Positive number of Gaussian SDs for reference extraction.
#' @param sigmainterference Non-negative offset in Gaussian SDs, no larger than
#'   searchFactor, used only for interference.
#' @param mzTrim Non-negative half-width for trimming a single target; zero
#'   retains the full spectra. Multiple targets require zero.
#' @param numSpikedPeaks Number of distinct acquired pixels receiving artifacts.
#' @param returnMat Logical; TRUE explicitly exports an aligned sparse matrix.
#'   This requires aligned input and no inserted mass rows or trimming.
#' @param verbose Logical; show reference-extraction progress.
#' @param seed Optional non-negative integer random seed.
#' @param outfile Optional new backing-file prefix; see [shrinkData()].
#' @return File-backed MSImagingArrays, retaining pixel/run/experiment metadata.
#'   With returnMat=TRUE, a [sparseIntensityMatrix()]. No source is overwritten.
#' @details Gaussian noise is abs(rnorm(n, mean(signal), sd(signal)*noiseFactor));
#'   one pixel has SD zero. Poisson uses mean(signal)*noiseFactor. Artifacts
#'   sample the established 101-point grid from maximum signal to five times
#'   that maximum. Interference uses Gaussian noise at mz plus the specified
#'   offset. Set.seed or seed makes random draws reproducible. Different runs
#'   must be selected explicitly before estimating a shared reference.
#'   All-zero queries fail explicitly. Memory includes extracted target signals
#'   and sampled noise, and grows with pixel and target counts.
#' @seealso [simulatespp()], [focusPlot()], [normalizeIntensity()]
#' @export
superimposeNoise <- function(x = NULL, spData = NULL, method, mz, fwhm, noiseFactor = 1,
                             searchFactor = 3, sigmainterference = 2, mzTrim = 0,
                             numSpikedPeaks = 10, returnMat = FALSE, verbose = FALSE,
                             seed = NULL, outfile = NULL) {
    if (is.null(x) == is.null(spData)) {
        stop("Supply exactly one of x or spData.")
    }
    if (is.null(x)) {
        x <- spData
    }
    .msiValidate(x, extraction = TRUE)
    method <- match.arg(method, c("Gaussian", "Poisson", "intensityArtifacts", "interference"))
    .msiBatchQueries(mz, fwhm, "sum")
    if (!length(mz) || anyDuplicated(mz)) {
        stop("mz must contain unique target masses.")
    }
    for (name in c("noiseFactor", "searchFactor", "sigmainterference", "mzTrim")) {
        value <- get(name)
        if (!is.numeric(value) || length(value) != 1L || !is.finite(value) || value < 0 ||
            (name == "searchFactor" && value == 0)) {
            stop(name, " is invalid.")
        }
    }
    if (method == "interference" && sigmainterference > searchFactor) {
        stop("sigmainterference must not exceed searchFactor.")
    }
    if (length(mz) > 1L && mzTrim > 0) {
        stop("mzTrim requires one target.")
    }
    for (name in c("returnMat", "verbose")) {
        if (!is.logical(get(name)) || length(get(name)) != 1L || is.na(get(name))) {
            stop(name, " must be TRUE or FALSE.")
        }
    }
    n <- .msiNumberOfPixels(x)
    if (!is.numeric(numSpikedPeaks) || length(numSpikedPeaks) != 1L || !is.finite(numSpikedPeaks) ||
        numSpikedPeaks != floor(numSpikedPeaks) || numSpikedPeaks < 0 ||
        (method == "intensityArtifacts" && numSpikedPeaks > n)) {
        stop("numSpikedPeaks must select valid distinct pixels.")
    }
    if (!is.null(seed)) {
        if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) || seed < 0 ||
            seed != floor(seed) || seed > .Machine$integer.max) {
            stop("seed must be a non-negative integer.")
        }
    }
    masses <- if (method == "interference") {
        mz + fwhm / (2 * sqrt(2 * log(2))) * sigmainterference
    } else {
        mz
    }
    .msiValidateMasses(masses)
    if (returnMat && (!methods::is(x, "MSImagingExperiment") || mzTrim > 0 ||
        any(!masses %in% Cardinal::mz(x)))) {
        stop("returnMat requires aligned input without inserted masses or trimming.")
    }
    values <- .msiExtractIons(x, mz, fwhm * searchFactor / 3, method = "sum", verbose = verbose)
    if (any(Matrix::colSums(values) == 0)) {
        stop("No positive reference signal for one or more target masses.")
    }
    if (!is.null(seed)) {
        set.seed(seed)
    }
    spikes <- if (method == "intensityArtifacts") {
        sample.int(n, numSpikedPeaks)
    } else {
        integer()
    }
    noise <- lapply(seq_along(mz), function(j) {
        signal <- as.numeric(values[, j])
        if (method == "Poisson") {
            return(stats::rpois(n, mean(signal) * noiseFactor))
        }
        if (method == "intensityArtifacts") {
            result <- numeric(n)
            result[spikes] <- sample(seq(max(signal), 5 * max(signal), length.out = 101L), length(spikes), replace = TRUE)
            return(result)
        }
        abs(stats::rnorm(n, mean(signal), if (n > 1L) {
            stats::sd(signal) * noiseFactor
        } else {
            0
        }))
    })
    if (returnMat) {
        result <- createSparseMat(x)
        for (j in seq_along(masses)) {
            column <- match(masses[j], result$mzAxis)
            result$spmat[, column] <- result$spmat[, column] + noise[[j]]
        }
        return(result)
    }
    transform <- function(spectrum, pixel) {
        if (mzTrim > 0) {
            keep <- abs(spectrum$mz - mz) <= mzTrim
            spectrum <- list(mz = spectrum$mz[keep], intensity = spectrum$intensity[keep])
        }
        for (j in seq_along(masses)) {
            index <- match(masses[j], spectrum$mz)
            if (is.na(index)) {
                spectrum$mz <- c(spectrum$mz, masses[j])
                spectrum$intensity <- c(spectrum$intensity, noise[[j]][pixel])
            } else {
                spectrum$intensity[index] <- spectrum$intensity[index] + noise[[j]][pixel]
            }
        }
        order <- order(spectrum$mz)
        list(mz = spectrum$mz[order], intensity = spectrum$intensity[order])
    }
    .msiRewriteSpectra(
        x, transform, outfile, "moleculaR simulated noise",
        list(
            method = method, mz = mz, fwhm = fwhm, noiseFactor = noiseFactor,
            searchFactor = searchFactor, sigmainterference = sigmainterference,
            mzTrim = mzTrim, numSpikedPeaks = numSpikedPeaks, seed = seed
        )
    )
}
