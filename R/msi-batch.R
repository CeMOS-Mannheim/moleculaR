# Shared spatial preparation occurs once, before dropping acquired zero pixels.
.msiBatchDomain <- function(x, spwin) {
    .msiValidate(x, extraction = TRUE)
    coordinates <- .msiCoordinates(x)
    if (is.atomic(spwin) && length(spwin) == 1L && is.na(spwin)) {
        spwin <- createSpatialWindow(coordinates, plot = FALSE)
    }
    if (!inherits(spwin, "owin")) {
        stop("spwin must be a spatstat owin window.")
    }
    if (!all(spatstat.geom::inside.owin(coordinates$x, coordinates$y, spwin))) {
        stop("spwin must contain every acquired pixel centre.")
    }
    list(coordinates = coordinates, window = spatstat.geom::as.polygonal(spwin))
}

# Missing targets are placeholders, not fabricated masses. Model failures for
# a real target are errors even when that target eventually has no signal.
.msiBatchTargets <- function(m, fwhmObj, method, verifiedMasses, confirmedOnly) {
    if (!is.numeric(m) || any(is.nan(m)) || any(!is.na(m) & (!is.finite(m) | m <= 0))) {
        stop("m must be numeric, with positive finite masses or NA placeholders.")
    }
    if (!is.logical(confirmedOnly) || length(confirmedOnly) != 1L || is.na(confirmedOnly)) {
        stop("confirmedOnly must be TRUE or FALSE.")
    }
    .msiNearestMass(1, verifiedMasses, 0) # Validate annotations even for empty input.
    indices <- which(!is.na(m))
    if (!inherits(fwhmObj, "fwhm")) {
        stop("fwhmObj must be an S3 object of type 'fwhm'.")
    }
    widths <- if (length(indices)) {
        getFwhm(fwhmObj, m[indices])
    } else {
        numeric()
    }
    .msiBatchQueries(m[indices], widths, method)
    confirmed <- vapply(seq_along(indices), function(i) {
        !is.na(.msiNearestMass(
            m[indices[i]], verifiedMasses,
            .msiValidateTarget(m[indices[i]], widths[i], method)
        ))
    }, logical(1))
    keep <- if (confirmedOnly) {
        confirmed
    } else {
        rep(TRUE, length(indices))
    }
    list(
        indices = indices[keep], mz = m[indices][keep], fwhm = widths[keep],
        confirmed = confirmed[keep]
    )
}

# Convert one sparse analyte column at a time, retaining the full acquired domain.
.msiBatchPatterns <- function(values, targets, domain, metadata = NULL) {
    patterns <- lapply(seq_along(targets$mz), function(j) {
        # A sparse column is expanded only for one analyte at a time.
        signal <- as.numeric(values[, j])
        detected <- which(signal > 0)
        if (!length(detected)) {
            return(NULL)
        }
        extra <- if (is.null(metadata)) {
            list()
        } else {
            metadata[[targets$indices[j]]]
        }
        analytePointPattern(
            x = domain$coordinates$x[detected],
            y = domain$coordinates$y[detected], win = domain$window,
            intensity = signal[detected], mzVals = targets$mz[j],
            metaData = c(list(mzConfirmed = targets$confirmed[j]), extra)
        )
    })
    patterns <- Filter(Negate(is.null), patterns)
    if (!length(patterns)) {
        return(.emptyAnalytePointPattern(domain$window))
    }
    superimposeAnalytes(patterns, spWin = domain$window, check = FALSE)
}

# Shared batch coordinator for explicit mass lists and lipid database searches.
.searchCardinalAnalytes <- function(spData, fwhmObj, spwin, m, numCores, wMethod,
                                    verifiedMasses, confirmedOnly, verbose,
                                    chunkSize, BPPARAM, cache, metadata = NULL) {
    domain <- .msiBatchDomain(spData, spwin)
    targets <- .msiBatchTargets(m, fwhmObj, wMethod, verifiedMasses, confirmedOnly)
    backend <- .msiBatchBackend(numCores, BPPARAM)
    values <- .msiExtractIons(
        spData, targets$mz, targets$fwhm, wMethod,
        chunkSize, backend, cache, verbose
    )
    .msiBatchPatterns(values, targets, domain, metadata)
}
