#' Create a collective projection probability map directly from MSI data
#'
#' Extract a group of analytes and calculate their collective probability map
#' in one call. Supply either target masses or a selected SwissLipids database.
#' CPPM performs one shared batch extraction, removes repeated target masses
#' by default, standardizes each retained analyte by default, and calls
#' [probMap()] on the combined point pattern.
#'
#' @inheritParams MPM
#' @param fwhmObj An `fwhm` model returned by [estimateFwhm()], [useDefaultFwhm()]
#'   or [fwhm()]. The batch extractor evaluates this model at each requested mass,
#'   including theoretical adduct masses from `sldb`. CPPM does not estimate
#'   peak widths from the MSI dataset itself.
#' @param m A numeric vector of positive finite target m/z values, in Da. `NA`
#'   placeholders are skipped, as in [batchAnalyteSearch()]. Supply either `m`
#'   or `sldb`, not both. Targets are not snapped to observed masses.
#' @param standardize If `TRUE` (default), call [transformIntensity()] with
#'   `method = "z-score"` and its default positive range scaling. This operates
#'   separately on each analyte, so a large signal from one analyte does not
#'   dominate solely because of its intensity scale. The final intensities lie
#'   in the existing positive range, approximately `(0, 1]`; they are not left
#'   as negative/positive z-scores. Use `FALSE` to retain extracted intensities.
#' @param deduplicate If `TRUE` (default), call [filterDuplicates()] before
#'   standardization. For each exactly repeated theoretical m/z, keep the first
#'   detected analyte and its metadata. This removes repeated mass contributions,
#'   not repeated spatial pixel coordinates. It does not resolve isobaric
#'   molecules. Use `FALSE` to retain every detected query or lipid annotation.
#' @param numCores Number of extraction workers, default one (serial). Values
#'   above one use the existing cross-platform Snow backend. This does not
#'   parallelize `probMap()` or its bandwidth search.
#' @param chunkSize Optional positive number of pixels per outer extraction
#'   block. `NULL` uses Cardinal's configured defaults. See [batchAnalyteSearch()].
#' @param BPPARAM Optional BiocParallel extraction backend. Leave `numCores`
#'   at one when supplying it. Caller-started backends remain running;
#'   backends started by extraction are stopped when extraction finishes.
#' @param cache Optional caller-owned, unlocked environment retaining the last
#'   sparse extraction. Repeated identical queries can reuse it, provided the
#'   data and backing files are unchanged. Standardization and probability
#'   mapping still run on each call; the cache stores extraction results only.
#' @param sldb Optional SwissLipids data frame, normally selected from
#'   [loadSwissDB()]. With `m = NULL`, CPPM calls [batchLipidSearch()] on this
#'   table and preserves its lipid/adduct metadata. Select the intended lipid
#'   group before calling CPPM. No database is loaded or chosen automatically.
#' @param adduct Adducts to search when `sldb` is supplied: any of `"M-H"`,
#'   `"M+H"`, `"M+Na"` and `"M+K"`. Select those appropriate for the acquisition.
#'   The default contains all four, matching [batchLipidSearch()]. Do not supply
#'   this argument for a numeric mass panel.
#' @param verbose If `TRUE` (default), use `cat()` to announce batch extraction,
#'   duplicate handling, intensity standardization and probability mapping,
#'   followed by a summary. Disabled steps are explicitly identified. `FALSE`
#'   suppresses signposts and extraction/bandwidth progress, but not warnings.
#'
#' @details
#' With a mass panel, the default workflow is [batchAnalyteSearch()], followed
#' by [filterDuplicates()], [transformIntensity()] and [probMap()]. A database
#' query uses [batchLipidSearch()] instead of `batchAnalyteSearch()`. The map is
#' calculated from the combined analyte points, not from separately calculated
#' single-analyte maps. All acquired pixels remain part of the extraction window,
#' including those without signal for any requested target.
#'
#' Both `standardize` and `deduplicate` default to `TRUE`. These choices can
#' change the resulting map relative to mapping the raw batch output. To recover
#' the direct `probMap(batchAnalyteSearch(...))` workflow, set both to `FALSE`
#' and use the same mapping arguments and seed. For lipid queries, repeated
#' exact masses can represent different annotations or adducts; deduplication
#' deliberately keeps only the first detected annotation for each mass.
#'
#' Standardization requires at least two detected points with varying finite
#' intensities for every retained analyte. Constant or singleton signals raise
#' an error explaining how to disable standardization or revise the target
#' group. Analytes are not silently discarded to make standardization succeed.
#' Undetected targets are omitted by the extractor. If no target survives
#' extraction or annotation filtering, CPPM stops before spatial analysis.
#'
#' Additional mapping arguments in `...` are passed to [probMap()] unchanged.
#' The default bandwidth is currently fixed at 2.25 coordinate units; use
#' `bw = "auto"` or `bwMethod = "scott"` to request automatic selection.
#' Set `seed` for repeatable CSR generation. FWHM estimation, data import and
#' intensity normalization remain explicit preceding steps.
#'
#' A `reference` point pattern or precomputed `csrMoi` supplied through `...`
#' is used as supplied by `probMap()`. Prepare its intensities consistently with
#' the final collective pattern, particularly when standardization is enabled.
#'
#' @return A `molProbMap` object, ready for `plot(result, what = "MPM")`.
#'   The plotting option `"MPM"` also displays collective maps. `result$sppMoi`
#'   contains the combined pattern actually used for mapping, including the
#'   selected duplicate/standardization treatment and any requested edge erosion.
#'   Lipid metadata remains attached for retained annotations. `result$bw`
#'   records the bandwidth used. The live MSI dataset is not stored in the map.
#' @seealso [MPM()], [batchAnalyteSearch()], [batchLipidSearch()], [probMap()]
#' @examples
#' example <- readExampleData()
#' masses <- c(760.5851, 788.5447, 788.5447)
#' # Defaults remove the repeated mass and standardize each retained analyte.
#' result <- CPPM(example$msData, example$fwhmObj, m = masses,
#'                seed = 1, verbose = FALSE)
#' plot(result, what = "MPM")
#' result$sppMoi$metaData
#' # Preserve original extracted intensities and every repeated query:
#' raw <- CPPM(example$msData, example$fwhmObj, m = masses,
#'             standardize = FALSE, deduplicate = FALSE,
#'             seed = 1, verbose = FALSE)
#' # A lipid group can be supplied instead of a numeric mass panel:
#' # lipids <- loadSwissDB()
#' # pc <- lipids[lipids$lipidGroup == "PC(x:x)", , drop = FALSE]
#' # result <- CPPM(example$msData, example$fwhmObj, sldb = pc,
#' #                adduct = "M+H", seed = 1)
#' @md
#' @export
CPPM <- function(spData, fwhmObj, m = NULL, spwin = NA, wMethod = "Gaussian",
                 verifiedMasses = NA, confirmedOnly = FALSE,
                 standardize = TRUE, deduplicate = TRUE,
                 numCores = 1L, chunkSize = NULL, BPPARAM = NULL,
                 cache = NULL, verbose = TRUE, sldb = NULL,
                 adduct = c("M-H", "M+H", "M+Na", "M+K"), ...) {
    .mapWorkflowFlag(verbose, "verbose")
    .mapWorkflowFlag(standardize, "standardize")
    .mapWorkflowFlag(deduplicate, "deduplicate")
    if (is.null(m) == is.null(sldb)) {
        stop("Supply either target masses in m or a selected lipid database in sldb, but not both.")
    }
    if (!is.null(m) && !missing(adduct)) {
        stop("adduct is only used with sldb; omit it for a numeric mass panel.")
    }
    .mapWorkflowStep(verbose, "CPPM", 1, 4, "Extracting all target point patterns in a shared batch.")
    pattern <- if (is.null(sldb)) {
        batchAnalyteSearch(spData, fwhmObj, spwin = spwin, m = m,
            numCores = numCores, wMethod = wMethod, verifiedMasses = verifiedMasses,
            confirmedOnly = confirmedOnly, verbose = verbose, chunkSize = chunkSize,
            BPPARAM = BPPARAM, cache = cache)
    } else {
        batchLipidSearch(spData, fwhmObj, spwin = spwin, sldb = sldb, adduct = adduct,
            numCores = numCores, wMethod = wMethod, verifiedMasses = verifiedMasses,
            confirmedOnly = confirmedOnly, verbose = verbose, chunkSize = chunkSize,
            BPPARAM = BPPARAM, cache = cache)
    }
    if (!pattern$n) {
        stop("No analyte signal was detected for this query and confirmation setting.")
    }
    .mapWorkflowStep(verbose, "CPPM", 2, 4, if (deduplicate) {
        "Removing duplicate exact masses; keeping the first detected annotation."
    } else {
        "Keeping repeated masses and annotations (deduplicate = FALSE)."
    })
    if (deduplicate) {
        pattern <- filterDuplicates(pattern)
    }
    .mapWorkflowStep(verbose, "CPPM", 3, 4, if (standardize) {
        "Standardizing each analyte, then scaling its intensities to a positive range."
    } else {
        "Keeping extracted intensities (standardize = FALSE)."
    })
    if (standardize) {
        for (id in pattern$metaData$idx) {
            signal <- pattern$marks$intensity[pattern$marks$idx == id]
            if (length(signal) < 2L || !is.finite(stats::sd(signal)) || stats::sd(signal) <= 0) {
                stop("Some analytes have constant or insufficient signal. Set standardize = FALSE or remove those analytes.")
            }
        }
        pattern <- transformIntensity(pattern, method = "z-score")
    }
    .mapWorkflowStep(verbose, "CPPM", 4, 4, "Calculating the collective projection probability map.")
    result <- probMap(pattern, verbose = verbose, ...)
    .mapWorkflowComplete(result, verbose, "CPPM")
    result
}
