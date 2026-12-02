#' Analyte detection in an MSI dataset
#'
#' Detect an analyte directly in a native Cardinal MSI object.
#'
#' @param m the mass to be queried (in Da).
#' @param fwhm the fwhm at 'm'.
#' @param spData A Cardinal 'MSImagingArrays' or 'MSImagingExperiment' object
#'   with known centroided spectra from a single run and no queued preprocessing.
#' @param wMethod wighting method; c("Gaussian", "sum", "max", "mean").
#' @param spwin optional, an object of type `owin`. If not given the function tries to generate the
#' spatial window out of the coordinates of all points of the dataset stored in `spData` (default behavior).
#' @param verifiedMasses an optional numeric vector of m/z values that are (externally) verified to
#' be real molecular entities with a certain confidence, ex. 'mz' column of a METASPACE
#' annotation result.
#' @param confirmedOnly if `TRUE`, returns detections only if confirmed by `verifiedMasses`.
#' @param metaData optional named list with additional identifiers for the analyte
#' under study, ex. list(lipidID = "..", sumformular = "..", ..). This will be passed to the `metaData`
#' slot of the resulting `analytePointPattern` object.
#'
#' @return An analyte point patter of type `ppp` and `analytePointPattern` containing the hits for
#' `m` in `msData`. If `confirmedOnly = TRUE` then only these hits are returned.
#'   No detections return an empty `ppp`, matching the legacy convention.
#'
#' @details For Cardinal input, select measured peaks inclusively within three
#'   Gaussian standard deviations of `m`, where sigma = fwhm / (2 * sqrt(2 * log(2))).
#'   Gaussian weights use [gaussWeight()]. This strict interval can exclude peaks
#'   included by the legacy nearest-index boundary selection.
#'
#'   For unaligned arrays, `mean` averages measured peaks inside each spectrum's
#'   interval, including stored zeros. For shared-axis experiments, it averages
#'   all selected features including zero-filled missing peaks. These denominators
#'   can differ; arrays do not reconstruct the legacy global feature axis.
#'   Empty intervals return zero for every method. Invalid retrieved spectral
#'   values raise errors. Duplicate and unsorted measured peaks are supported.
#'
#'   All acquired pixels, including zero analyte intensities, define the spatial
#'   window. Only positive intensities become points. Multiple runs or spatial
#'   z planes must be subset explicitly with Cardinal. Call `Cardinal::process()`
#'   before extraction if preprocessing is queued. User metadata names must be
#'   unique and exclude the reserved fields `idx`, `mzVals`, and `mzConfirmed`.
#'
#' @export
#' @md
#'
searchAnalyte <- function(m, fwhm, spData, wMethod = "Gaussian", spwin = NA,
                          verifiedMasses = NA, confirmedOnly = FALSE, metaData = list()) {
    tolerance <- .msiValidateTarget(m, fwhm, wMethod)
    .msiValidate(spData, extraction = TRUE)

    if (!is.logical(confirmedOnly) || length(confirmedOnly) != 1L || is.na(confirmedOnly)) {
        stop("confirmedOnly must be TRUE or FALSE.")
    }

    # Reserved names link point marks to analyte metadata. Caller-supplied names
    # must not shadow those identifiers or the annotation-confirmation field.
    invalidMetadata <- !is.list(metaData)

    if (!invalidMetadata && length(metaData)) {
        metadataNames <- names(metaData)
        reservedNames <- c("idx", "mzVals", "mzConfirmed")

        invalidMetadata <- is.null(metadataNames) ||
            anyNA(metadataNames) ||
            any(!nzchar(metadataNames)) ||
            anyDuplicated(metadataNames) ||
            any(metadataNames %in% reservedNames)
    }

    if (invalidMetadata) {
        stop("metaData must be a named list with unique names excluding idx, mzVals, mzConfirmed.")
    }

    # Build/validate the window before discarding any analyte zeros. Acquired
    # zero pixels belong to the tissue domain even though they are not detections.
    coordinates <- .msiCoordinates(spData)

    if (is.atomic(spwin) && length(spwin) == 1L && is.na(spwin)) {
        spwin <- createSpatialWindow(coordinates, plot = FALSE)
    }

    if (!inherits(spwin, "owin")) {
        stop("spwin must be a spatstat owin window.")
    }

    if (!all(spatstat.geom::inside.owin(coordinates$x, coordinates$y, spwin))) {
        stop("spwin must contain every acquired pixel centre.")
    }

    spwin <- spatstat.geom::as.polygonal(spwin)
    confirmed <- !is.na(.msiNearestMass(m, verifiedMasses, tolerance))

    # An unconfirmed query can return before reading any spectral values.
    if (confirmedOnly && !confirmed) {
        return(.emptyAnalytePointPattern(spwin))
    }

    intensities <- .msiExtractIon(spData, m, fwhm, method = wMethod)
    detected <- which(intensities > 0)

    if (!length(detected)) {
        return(.emptyAnalytePointPattern(spwin))
    }

    analytePointPattern(
        x = coordinates$x[detected],
        y = coordinates$y[detected],
        win = spwin,
        intensity = intensities[detected],
        mzVals = m,
        metaData = c(list(mzConfirmed = confirmed), metaData)
    )
}
