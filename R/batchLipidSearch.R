#' Batch lipid detection in an MSI dataset
#'
#' This applies `moleculaR::searchAnalyte` on a given MSI dataset against the entire SwissLipids database
#' taking into account the different ionization statuses (i.e. adducts).
#'
#' @param spData A native Cardinal `MSImagingArrays` or `MSImagingExperiment`,
#' @param fwhmObj an S3 object of type `fwhm` with the estimated fwhm data.
#' @param spwin optional, an object of type `owin`. If not given the function tries to generate the
#' spatial window out of the coordinates of all points of the dataset stored in `spData` (default behavior).
#' @param sldb the SwissLipid database loaded as a data.frame.
#' @param adduct a character vector specifying the ionisation status of interest, c("M-H", "M+H", "M+Na", "M+K").
#' @param numCores Number of workers. Cardinal uses serial execution by default
#'   and cross-platform BiocParallel SnowParam workers when greater than one.
#' @param wMethod wighting method; c("Gaussian", "sum", "max", "mean").
#' @param verifiedMasses an optional numeric vector of m/z values that are (externally) verified to
#' be real molecular entities with a certain confidence, ex. 'mz' column of a METASPACE
#' annotation result.
#' @param confirmedOnly if `TRUE`, returns detections only if confirmed by `verifiedMasses`.
#' @param verbose Logical; show pixel-block progress for Cardinal input.
#' @param chunkSize Cardinal pixel block size; see [batchAnalyteSearch()].
#' @param BPPARAM Optional Cardinal BiocParallel backend; see [batchAnalyteSearch()].
#' @param cache Optional environment for the last Cardinal extraction; see
#'   [batchAnalyteSearch()]. Backing data must remain immutable while cached.
#'
#' @details For Cardinal input, generate all requested theoretical adduct masses
#'   before reading spectra. One batch extraction preserves database-row order,
#'   the established M-H, M+H, M+Na, M+K ordering, repeated masses and lipid
#'   metadata. Missing masses are skipped. Confirmation uses exactly the same
#'   three-sigma rule as [searchAnalyte()], without the legacy database prefilter.
#'
#' @return An analyte point patter of type `ppp` and `analytePointPattern` containing all lipid hits identified in the
#' MSI dataset `spData` for the specified `adduct` formations taking into account the `fwhm` information.
#'
#' @export
#'

batchLipidSearch <- function(spData, fwhmObj, spwin = NA, sldb,
                             adduct = c("M-H", "M+H", "M+Na", "M+K"),
                             numCores = 1L, wMethod = "Gaussian", verifiedMasses = NA,
                             confirmedOnly = FALSE, verbose = TRUE,
                             chunkSize = NULL, BPPARAM = NULL, cache = NULL) {
    .msiValidate(spData, extraction = TRUE)
    queries <- .msiLipidQueries(sldb, adduct)
    .searchCardinalAnalytes(spData, fwhmObj, spwin, queries$mz, numCores,
        wMethod, verifiedMasses, confirmedOnly, verbose, chunkSize, BPPARAM,
        cache,
        metadata = queries$metadata
    )
}

# Database processing is independent of spectral access. Preserve row order and
# the historical adduct order, including distinct annotations at repeated masses.
# Expand selected SwissLipids adduct columns and retain each query's source metadata.
.msiLipidQueries <- function(sldb, adduct) {
    columns <- c(
        "M-H" = "Exact m/z of [M-H]-", "M+H" = "Exact m/z of [M+H]+",
        "M+Na" = "Exact m/z of [M+Na]+", "M+K" = "Exact m/z of [M+K]+"
    )
    if (!is.character(adduct) || anyNA(adduct)) {
        stop("adduct must be a character vector.")
    }
    adduct[adduct == "M+k"] <- "M+K"
    if (any(!adduct %in% names(columns))) {
        stop("Unsupported adduct.")
    }
    adduct <- names(columns)[names(columns) %in% adduct]
    required <- c(
        "Lipid ID", "Formula (pH7.3)", "Abbreviation*", "numDoubleBond",
        "lipidGroup", "chainLength", unname(columns[adduct])
    )
    if (!is.data.frame(sldb) || !all(required %in% names(sldb))) {
        stop("sldb must contain lipid metadata and the requested adduct mass columns; use loadSwissDB().")
    }
    if (!all(vapply(sldb[unname(columns[adduct])], is.numeric, logical(1)))) {
        stop("Requested lipid mass columns must be numeric.")
    }
    rows <- rep(seq_len(nrow(sldb)), each = length(adduct))
    adducts <- rep(adduct, times = nrow(sldb))
    masses <- vapply(seq_along(rows), function(i) {
        sldb[[columns[adducts[i]]]][rows[i]]
    }, numeric(1))
    metadata <- lapply(seq_along(rows), function(i) {
        row <- rows[i]
        list(
            mode = if (adducts[i] == "M-H") {
                "negative"
            } else {
                "positive"
            },
            adduct = adducts[i], lipidID = sldb[["Lipid ID"]][row],
            sumformula = sldb[["Formula (pH7.3)"]][row], abbrev = sldb[["Abbreviation*"]][row],
            numDoubleBonds = sldb$numDoubleBond[row], lipidClass = sldb$lipidGroup[row],
            chainLength = sldb$chainLength[row]
        )
    })
    list(mz = masses, metadata = metadata)
}
