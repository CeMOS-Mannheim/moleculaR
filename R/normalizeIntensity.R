#' Normalize Intensity
#'
#' This normalizes spectral intensities based on a number of different methods.
#'
#' @param x A native Cardinal MSImagingArrays or MSImagingExperiment object.
#' @param method The normalization method, one of
#' c('medianFoldChange', 'RMS', 'TIC', 'median', 'IS').
#' @param meanMethod Reference aggregation for medianFoldChange: mean, median or sum.
#' @param mz A numeric, the m/z value of the internal standard (IS) -
#' only relevant for `method='IS'`.
#' @param tol A numeric, the absolute tolerance for m/z (in Da) -
#' only relevant for `method='IS'`.
#' @param scale Native input only: positive output scale, or NA for Cardinal's
#'   defaults (maximum spectrum length/shared feature count for TIC/RMS, one
#'   otherwise). Use one for division-only normalization.
#' @param zeroAsMissing Native medianFoldChange only: interpret shared zeros as
#'   absent centroid peaks (TRUE), or explicitly observed zeros (FALSE).
#' @param outfile Native input only: new intensity backing file. Defaults to
#'   temporary session storage. Keep this file and the original m/z source files
#'   accessible, or provide a persistent destination. Existing paths are refused.
#' @param featureChunkSize Optional feature rows per reference block for native
#'   medianFoldChange. The default targets Cardinal's byte budget, or 16 MiB.
#' @param BPPARAM Optional native BiocParallel backend; serial by default.
#' @param verbose Logical; show native processing progress.
#'
#' @details
#' Native TIC and RMS use Cardinal/matter rescaling. Empty/all-zero spectra
#' remain zero. Non-finite inputs and undefined nonzero-spectrum factors raise
#' errors. Default TIC/RMS scales differ from legacy values.
#'
#' IS first matches the nearest mass within the absolute `tol` on each sorted
#' mass axis and computes all pixel divisors. For a nonzero spectrum whose IS
#' is absent or zero, borrow the divisor from the spatially nearest pixel with
#' an originally observed positive IS in the same run. Distance is Euclidean
#' in the supplied x/y coordinate units; equal-distance ties keep the earliest
#' input pixel. Imputed values never serve as donors. If an affected run has no
#' valid donor, stop before creating an output file. Divide each spectrum by
#' its completed divisor (`IS intensity / scale`); do not zero the spectrum.
#' This replaces the earlier native zero-fill policy. No median fill is used.
#'
#' For IS, pixelData records `moleculaRISRawFactor`, `moleculaRISFactorImputed`
#' and `moleculaRISSourcePixel`, alongside the applied
#' `moleculaRNormalizationFactor`. Source indices refer to input acquisition
#' order, not a pixel name. Valid donors refer to themselves. Empty/zero spectra
#' have applied divisor one and source NA because no division is needed.
#' Factors are recorded in pixelData and completed processing in Cardinal history.
#' Existing queued preprocessing must be processed explicitly before this call.
#'
#' Native medianFoldChange requires aligned centroided MSImagingExperiment data.
#' Reference-zero features are excluded from ratios; zeroAsMissing controls the
#' interpretation of other zeros. Arrays are never aligned implicitly.
#'
#' @return
#' Native input returns the same Cardinal class with completed, file-backed
#' intensities in a new backing file.
#'
#' @references
#' 1. Veselkov, Kirill, et al. "BASIS: High-performance bioinformatics platform for processing of large-scale mass
#'    spectrometry imaging data in chemically augmented histology." Scientific reports 8.1 (2018): 1-11.
#' 2. Deininger, Sören-Oliver, et al. "Normalization in MALDI-TOF imaging datasets of proteins: practical
#'    considerations." Analytical and bioanalytical chemistry 401.1 (2011): 167-181.
#'
#'
#' @export
#' @md
#'

normalizeIntensity <- function(x, method, meanMethod = "mean", mz = NULL, tol = NULL,
                               scale = NA_real_, zeroAsMissing = TRUE, outfile = NULL,
                               featureChunkSize = NULL, BPPARAM = NULL, verbose = FALSE) {
    .msiCheckProcessing(x)
    method <- match.arg(method, c("TIC", "RMS", "median", "IS", "medianFoldChange"))
    if (!is.logical(zeroAsMissing) || length(zeroAsMissing) != 1L || is.na(zeroAsMissing)) {
        stop("zeroAsMissing must be TRUE or FALSE.")
    }
    if (!is.logical(verbose) || length(verbose) != 1L || is.na(verbose)) {
        stop("verbose must be TRUE or FALSE.")
    }
    if (is.logical(scale) && identical(scale, NA)) {
        scale <- NA_real_
    }
    if (!is.numeric(scale) || length(scale) != 1L || is.nan(scale) ||
        (!is.na(scale) && (!is.finite(scale) || scale <= 0))) {
        stop("scale must be NA or a positive finite number.")
    }
    if (is.na(scale)) {
        # Match Cardinal's default TIC/RMS scale to the spectrum/feature count.
        scale <- if (method %in% c("TIC", "RMS")) {
            if (methods::is(x, "MSImagingArrays")) {
                max(lengths(Cardinal::mz(x)))
            } else {
                length(Cardinal::mz(x))
            }
        } else {
            1
        }
        scale <- max(1, scale)
    }
    if (method == "IS") {
        if (!is.numeric(mz) || length(mz) != 1L || !is.finite(mz) || mz <= 0 ||
            !is.numeric(tol) || length(tol) != 1L || !is.finite(tol) || tol < 0) {
            stop("IS requires a positive finite mz and a non-negative finite absolute tol.")
        }
    }
    if (method == "medianFoldChange" && length(unique(.msiRun(x))) != 1L) {
        stop("Select one run before estimating a fold-change reference.")
    }
    # Compute any shared reference before the per-spectrum factor pass.
    reference <- if (method == "medianFoldChange") {
        .msiFoldReference(x, meanMethod, zeroAsMissing, featureChunkSize)
    } else {
        numeric()
    }
    backend <- .msiBatchBackend(1, BPPARAM)
    started <- !BiocParallel::bpisup(backend)
    if (started) {
        .msiStartBackend(backend)
        on.exit(BiocParallel::bpstop(backend), add = TRUE)
    }
    factors <- Cardinal::spectrapply(x, .msiNormalizationFactor,
        index = "mz",
        method = method, reference = reference, standard = mz, tolerance = tol,
        zeroAsMissing = zeroAsMissing, scale = scale, simplify = TRUE,
        BPPARAM = backend, verbose = FALSE
    )
    factors <- matrix(as.numeric(factors), nrow = 2)
    rawFactors <- factors[1, ]
    imputation <- if (method == "IS") {
        .msiFillISFactors(x, rawFactors, factors[2, ] > 0)
    }
    if (method == "IS") {
        factors[1, ] <- imputation$factor
        if (verbose) {
            cat("IS normalization: borrowed ", sum(imputation$imputed),
                " factor(s) from nearest valid pixels within each run.\n", sep = "")
        }
    }

    # Direct native backing avoids Cardinal 3.14/matter recursion when process()
    # combines thousands of separately backed results. Only one retrieved
    # spectrum is resident during this write pass; original m/z storage is kept.
    if (is.null(outfile)) {
        outfile <- tempfile("moleculaR-normalized-", fileext = ".bin")
    }
    if (!is.character(outfile) || length(outfile) != 1L || is.na(outfile) || !nzchar(outfile)) {
        stop("outfile must be a new intensity backing-file path.")
    }
    if (!dir.exists(dirname(outfile))) {
        stop("outfile must have an existing parent directory.")
    }
    if (file.exists(outfile)) {
        stop("Normalization output already exists; choose a new outfile.")
    }
    n <- .msiNumberOfPixels(x)
    arrays <- methods::is(x, "MSImagingArrays")
    complete <- FALSE
    on.exit(if (!complete && file.exists(outfile)) {
        unlink(outfile)
    }, add = TRUE)
    destination <- if (arrays) {
        matter::matter_list(
            data = NULL, path = outfile, type = "double", readonly = FALSE,
            lengths = lengths(Cardinal::mz(x)), names = names(Cardinal::intensity(x))
        )
    } else {
        matter::matter_mat(
            data = NULL, path = outfile, type = "double", readonly = FALSE,
            nrow = length(Cardinal::mz(x)), ncol = n,
            dimnames = dimnames(Cardinal::intensity(x))
        )
    }
    if (verbose) {
        progress <- utils::txtProgressBar(min = 0, max = n, style = 3)
        on.exit(close(progress), add = TRUE)
    }
    for (pixel in seq_len(n)) {
        spectrum <- .msiSpectrumVectors(x, pixel)
        value <- .msiNormalizeSpectrum(
            spectrum$intensity, spectrum$mz, method,
            reference, mz, tol, zeroAsMissing, scale, factor = factors[1, pixel]
        )
        if (arrays) {
            destination[[pixel]] <- value
        } else {
            destination[, pixel] <- value
        }
        if (verbose) {
            utils::setTxtProgressBar(progress, pixel)
        }
    }
    result <- x
    Cardinal::intensity(result) <- destination
    Cardinal::pixelData(result)$moleculaRNormalizationFactor <- factors[1, ]
    if (method == "IS") {
        Cardinal::pixelData(result)$moleculaRISRawFactor <- rawFactors
        Cardinal::pixelData(result)$moleculaRISFactorImputed <- imputation$imputed
        Cardinal::pixelData(result)$moleculaRISSourcePixel <- imputation$source
    }
    result <- .msiRecordProcessing(
        result, "moleculaR intensity normalization",
        list(
            method = method, scale = scale, meanMethod = meanMethod,
            zeroAsMissing = zeroAsMissing, mz = mz, tol = tol,
            missingIS = if (method == "IS") "nearest observed positive factor within run; Euclidean x/y; first input pixel breaks ties" else NULL,
            imputedFactors = if (method == "IS") sum(imputation$imputed) else NULL,
            implementation = "Cardinal/matter rescaling; streamed native intensity backing"
        )
    )
    complete <- TRUE
    result
}

# Build one reference value per aligned feature from bounded pixel blocks.
# When zeroAsMissing is TRUE, absent centroid peaks do not enter that reference.
.msiFoldReference <- function(x, meanMethod, zeroAsMissing, featureChunkSize) {
    if (!methods::is(x, "MSImagingExperiment")) {
        stop("medianFoldChange requires an aligned MSImagingExperiment; align arrays explicitly first.")
    }
    if (!isTRUE(ProtGenerics::centroided(x))) {
        stop("medianFoldChange requires known centroided shared features.")
    }
    meanMethod <- match.arg(meanMethod, c("mean", "median", "sum"))
    reference <- numeric(length(Cardinal::mz(x)))
    for (rows in .msiFeatureBlocks(x, featureChunkSize)) {
        block <- as.matrix(Cardinal::intensity(x)[rows, , drop = FALSE])
        .msiValidateIntensities(block)
        reference[rows] <- apply(block, 1, function(values) {
            if (zeroAsMissing) {
                values <- values[values > 0]
            }
            if (!length(values)) {
                return(0)
            }
            switch(meanMethod,
                mean = mean(values),
                median = stats::median(values),
                sum = sum(values)
            )
        })
    }
    if (any(!is.finite(reference))) {
        stop("Fold-change reference contains a non-finite value.")
    }
    reference
}

# Scalar factor plus whether the acquired spectrum has positive signal. Raw
# missing/zero standard factors are retained for the spatial filling pass.
.msiNormalizationFactor <- function(intensity, mz, method, reference, standard, tolerance,
                                    zeroAsMissing, scale) {
    # Resolve helpers explicitly so serialized Snow workers use this namespace.
    utils::getFromNamespace(".msiValidateMasses", "moleculaR")(mz)
    utils::getFromNamespace(".msiValidateIntensities", "moleculaR")(intensity, mz)
    positive <- any(intensity > 0)
    if (!positive && method != "IS") {
        return(c(factor = 1, positive = 0))
    }
    factor <- switch(method,
        TIC = sum(intensity),
        RMS = sqrt(mean(intensity^2)),
        median = stats::median(intensity),
        IS = {
            if (is.unsorted(mz)) {
                stop("Reference normalization requires sorted m/z values.")
            }
            index <- if (length(mz)) {
                matter::bsearch(standard, mz, nearest = TRUE)
            } else {
                NA_integer_
            }
            if (is.na(index) || abs(mz[index] - standard) > tolerance) {
                NA_real_
            } else {
                intensity[index]
            }
        },
        medianFoldChange = {
            keep <- reference > 0
            if (zeroAsMissing) {
                keep <- keep & intensity > 0
            }
            if (!any(keep)) {
                NA_real_
            } else {
                stats::median(intensity[keep] / reference[keep])
            }
        }
    )
    if (method != "IS" && positive && (!is.finite(factor) || factor <= 0)) {
        stop("Normalization factor is undefined or non-positive for a nonzero spectrum.")
    }
    c(factor = if (positive || method == "IS") {
        unname(factor / scale)
    } else {
        1
    }, positive = as.numeric(positive))
}

# Apply the completed IS factor vector, or the existing per-spectrum methods.
.msiNormalizeSpectrum <- function(intensity, mz, method, reference, standard, tolerance,
                                  zeroAsMissing, scale, factor = NULL) {
    if (method == "IS") {
        if (length(factor) != 1L || !is.finite(factor) || factor <= 0) {
            stop("IS normalization requires a resolved positive finite factor.")
        }
        value <- intensity / factor
        .msiValidateIntensities(value, mz)
        return(as.numeric(value))
    }
    summary <- .msiNormalizationFactor(
        intensity, mz, method, reference, standard,
        tolerance, zeroAsMissing, scale
    )
    if (!summary["positive"]) {
        return(intensity)
    }
    value <- switch(method,
        TIC = matter::rescale_sum(intensity, scale = scale),
        RMS = matter::rescale_rms(intensity, scale = scale),
        intensity / summary["factor"]
    )
    .msiValidateIntensities(value, mz)
    as.numeric(value)
}

# Resolve IS divisors before any output is written. Only original observations
# are donors, and different runs are separate spatial domains.
.msiFillISFactors <- function(x, raw, positive) {
    coordinates <- .msiCoordinates(x)
    runs <- .msiRun(x)
    applied <- raw
    source <- rep(NA_integer_, length(raw))
    valid <- positive & is.finite(raw) & raw > 0
    source[valid] <- which(valid)
    missing <- positive & !valid
    for (run in unique(runs[missing])) {
        targets <- which(missing & runs == run)
        donors <- which(valid & runs == run)
        if (!length(donors)) {
            stop("No positive internal-standard factor is available in run '", run,
                "'; missing factors cannot be filled. Check mz/tol or the IS signal.")
        }
        source[targets] <- .msiNearestISDonors(coordinates, targets, donors)
        applied[targets] <- raw[source[targets]]
    }
    applied[!positive] <- 1
    list(factor = applied, source = source, imputed = missing)
}

# Compiled nearest-neighbour searches avoid a missing-by-donor distance matrix.
# Request additional neighbours only for ties, then choose the first input row.
.msiNearestISDonors <- function(coordinates, targets, donors) {
    if (length(donors) == 1L) {
        return(rep.int(donors, length(targets)))
    }
    selected <- c(targets, donors)
    window <- spatstat.geom::owin(range(coordinates$x[selected]) + c(-1, 1),
                                 range(coordinates$y[selected]) + c(-1, 1))
    query <- spatstat.geom::ppp(coordinates$x[targets], coordinates$y[targets], window = window, check = FALSE)
    reference <- spatstat.geom::ppp(coordinates$x[donors], coordinates$y[donors], window = window, check = FALSE)
    result <- integer(length(targets))
    pending <- seq_along(targets)
    k <- 2L
    while (length(pending)) {
        nearest <- spatstat.geom::nncross(query[pending], reference,
            k = seq_len(k), squared = TRUE)
        distance <- as.matrix(nearest[, seq_len(k), drop = FALSE])
        indices <- as.matrix(nearest[, k + seq_len(k), drop = FALSE])
        if (any(!is.finite(distance[, 1])) || anyNA(indices[, 1])) {
            stop("Could not compute a finite nearest IS donor distance.")
        }
        for (i in seq_along(pending)) {
            tied <- which(distance[i, ] == distance[i, 1])
            result[pending[i]] <- min(donors[indices[i, tied]])
        }
        expand <- distance[, k] == distance[, 1] & k < length(donors)
        pending <- pending[expand]
        k <- min(2L * k, length(donors))
    }
    result
}
