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
    list(
        msData = readMsi(file.path(directory, "example.imzML"), memory = memory, verbose = FALSE),
        fwhmObj = useDefaultFwhm(),
        mtspc = utils::read.csv(file.path(directory, "annotations.csv")),
        sldb = readRDS(file.path(directory, "lipids.rds")),
        provenance = readRDS(file.path(directory, "provenance.rds"))
    )
}
