# Translate Cardinal's pixel-count or byte budget into a bounded number of pixels.
.msiBatchChunkSize <- function(n, chunkSize, x = NULL) {
    if (is.null(chunkSize)) {
        chunkSize <- Cardinal::getCardinalChunksize()
        if (length(chunkSize) != 1L || is.na(chunkSize)) {
            chunkSize <- ceiling(n / Cardinal::getCardinalNChunks())
        } else if (inherits(chunkSize, "size_bytes")) {
            if (is.null(x)) {
                stop("A Cardinal object is required for a byte-sized chunk budget.")
            }
            peaks <- if (methods::is(x, "MSImagingArrays")) {
                max(lengths(Cardinal::mz(x)))
            } else {
                length(Cardinal::mz(x))
            }
            # Cardinal accepts both record counts and typed byte budgets. This
            # conservative estimate covers double mass/intensity vectors for
            # the longest spectrum; output memory still grows with detections.
            chunkSize <- max(1, floor(as.numeric(chunkSize) / (16 * max(1, peaks))))
        }
    }
    if (!is.numeric(chunkSize) || length(chunkSize) != 1L || !is.finite(chunkSize) ||
        chunkSize < 1 || chunkSize != floor(chunkSize) || chunkSize > .Machine$integer.max) {
        stop("chunkSize must be a positive integer number of pixels.")
    }
    min(n, chunkSize)
}

# Precompute sorted unique queries and the map back to the caller's order.
.msiBatchQueries <- function(mz, fwhm, method) {
    if (!is.numeric(mz) || !is.numeric(fwhm) || length(mz) != length(fwhm)) {
        stop("mz and fwhm must be numeric vectors of equal length.")
    }
    .msiValidateTarget(1, 1, method)
    tolerance <- vapply(seq_along(mz), function(i) {
        .msiValidateTarget(mz[i], fwhm[i], method)
    }, numeric(1))
    ordering <- order(mz, fwhm)
    pairs <- data.frame(mz = mz[ordering], fwhm = fwhm[ordering])
    first <- !duplicated(pairs)
    map <- integer(length(mz))
    map[ordering] <- cumsum(first)
    selected <- ordering[first]
    mz <- mz[selected]
    tolerance <- tolerance[selected]

    # Conservative lookup bounds avoid losing an endpoint through subtraction
    # rounding. The worker always reapplies the exact single-search predicate.
    guard <- 2 * .Machine$double.eps * pmax(abs(mz), tolerance)
    list(
        mz = mz, fwhm = fwhm[selected], tolerance = tolerance,
        lower = mz - tolerance - guard, upper = mz + tolerance + guard, map = map
    )
}

# A worker returns only positive query values. Sort an unaligned spectrum once,
# then locate each interval by binary search; duplicates and stored zeros remain.
.msiAggregateIons <- function(intensity, mz, queries, method) {
    # Cardinal/matter may serialize this worker into a different environment.
    # Resolve package helpers explicitly instead of relying on copied globals.
    utils::getFromNamespace(".msiValidateMasses", "moleculaR")(mz)
    if (!is.numeric(intensity) || length(intensity) != length(mz) ||
        any(!is.finite(intensity)) || any(intensity < 0)) {
        stop("Retrieved intensities must be finite, non-negative, and match the m/z values.")
    }
    if (is.unsorted(mz)) {
        ordering <- order(mz, method = "radix")
        mz <- mz[ordering]
        intensity <- intensity[ordering]
    }
    left <- findInterval(queries$lower, mz, left.open = TRUE) + 1L
    right <- findInterval(queries$upper, mz)
    values <- numeric(length(queries$mz))
    for (j in which(left <= right)) {
        indices <- seq.int(left[j], right[j])
        selected <- indices[abs(mz[indices] - queries$mz[j]) <= queries$tolerance[j]]
        if (!length(selected)) {
            next
        }
        signal <- intensity[selected]
        values[j] <- switch(method,
            Gaussian = sum(signal * moleculaR::gaussWeight(mz[selected], queries$mz[j], queries$fwhm[j])),
            sum = sum(signal),
            mean = mean(signal),
            max = max(signal)
        )
    }
    if (any(!is.finite(values))) {
        stop("Aggregated analyte intensity is not finite.")
    }
    positive <- which(values > 0)
    list(j = positive, x = values[positive])
}

# Extract all queries in one spectral pass, keeping only positive detections
# in the sparse pixel-by-query result. Preserve duplicate queries and input order.
.msiExtractIons <- function(x, mz, fwhm, method = "Gaussian", chunkSize = NULL,
                            BPPARAM = BiocParallel::SerialParam(), cache = NULL,
                            verbose = FALSE) {
    .msiValidate(x, extraction = TRUE)
    queries <- .msiBatchQueries(mz, fwhm, method)
    n <- .msiNumberOfPixels(x)
    chunkSize <- .msiBatchChunkSize(n, chunkSize, x)
    if (!methods::is(BPPARAM, "BiocParallelParam")) {
        stop("BPPARAM must be a BiocParallelParam object.")
    }
    if (!is.logical(verbose) || length(verbose) != 1L || is.na(verbose)) {
        stop("verbose must be TRUE or FALSE.")
    }
    if (!is.null(cache) && (!is.environment(cache) || environmentIsLocked(cache))) {
        stop("cache must be NULL or an unlocked environment.")
    }

    # Store one request only. Native object identity includes in-memory values,
    # processing metadata and run/ROI order; file state covers backed spectra.
    key <- if (!is.null(cache)) {
        list(
            object = x, files = .msiBackingState(x),
            mz = mz, fwhm = fwhm, method = method, rule = "inclusive-three-sigma-v1"
        )
    }
    if (!is.null(cache) && exists(".moleculaR_ions", cache, inherits = FALSE)) {
        previous <- get(".moleculaR_ions", cache, inherits = FALSE)
        if (is.list(previous) && identical(previous$key, key)) {
            return(previous$values)
        }
    }
    result <- Matrix::sparseMatrix(
        i = integer(), j = integer(), x = numeric(),
        dims = c(n, length(mz))
    )
    if (!length(mz)) {
        return(result)
    }

    if (methods::is(x, "MSImagingExperiment")) {
        axis <- Cardinal::mz(x)
        .msiValidateMasses(axis)
        selected <- rep(FALSE, length(axis))
        for (j in seq_along(queries$mz)) {
            selected <- selected | abs(axis - queries$mz[j]) <= queries$tolerance[j]
        }
        if (!any(selected)) {
            return(result)
        }
        x <- x[which(selected), , drop = FALSE]
    }

    # Reuse a caller-started backend. Stop only a cluster that this call starts.
    started <- !BiocParallel::bpisup(BPPARAM)
    if (started) {
        .msiStartBackend(BPPARAM)
        on.exit(BiocParallel::bpstop(BPPARAM), add = TRUE)
    }
    starts <- seq.int(1, n, by = chunkSize)
    rows <- columns <- signals <- vector("list", length(starts))
    if (verbose) {
        progress <- utils::txtProgressBar(min = 0, max = n, style = 3)
        on.exit(close(progress), add = TRUE)
    }
    for (k in seq_along(starts)) {
        pixels <- seq.int(starts[k], min(n, starts[k] + chunkSize - 1))
        block <- .msiSelectPixels(x, pixels)
        values <- Cardinal::spectrapply(block,
            FUN = .msiAggregateIons,
            index = "mz", queries = queries, method = method, simplify = FALSE,
            verbose = FALSE, BPPARAM = BPPARAM
        )
        if (length(values) != length(pixels)) {
            stop("Cardinal batch extraction did not return one result per pixel.")
        }
        counts <- vapply(values, function(value) {
            length(value$j)
        }, integer(1))
        rows[[k]] <- rep.int(pixels, counts)
        columns[[k]] <- unlist(lapply(values, `[[`, "j"), use.names = FALSE)
        signals[[k]] <- unlist(lapply(values, `[[`, "x"), use.names = FALSE)
        if (verbose) {
            utils::setTxtProgressBar(progress, tail(pixels, 1L))
        }
    }
    result <- Matrix::sparseMatrix(
        i = unlist(rows, use.names = FALSE),
        j = unlist(columns, use.names = FALSE), x = unlist(signals, use.names = FALSE),
        dims = c(n, length(queries$mz))
    )
    result <- result[, queries$map, drop = FALSE]
    if (!is.null(cache)) {
        if (!identical(key$files, .msiBackingState(key$object))) {
            stop("Backing files changed during extraction; the result was not cached.")
        }
        assign(".moleculaR_ions", list(key = key, values = result), envir = cache)
    }
    result
}
