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
    .searchCardinalAnalyte(m, fwhm, spData, wMethod, spwin,
                           verifiedMasses, confirmedOnly, metaData)
}

.craeteEmptySpp <- function(spwin){

      # creates an empty spp compatible with the internal representation
      # of moleculaR

      return(spatstat.geom::ppp(x = integer(0),
                                y = integer(0),
                                marks = data.frame(idx = integer(0), intensity = numeric(0)),
                                window = spwin,
                                checkdup = FALSE,
                                drop = FALSE))
}

