#' lipidSearchList Class Constructor
#'
#' Store lipid listings, detected hits and lipid class labels together. This
#' public container can also organize results from other lipid-search workflows.
#'
#' @param lipidList a data.frame which lists entries of lipids.
#' @param hitsList a data.frame holding the lipids that were detected.
#' @param allClasses a character vector summarizing all classes taking part in the lipid search.
#'
#' @return
#' An S3 object of type 'lipidSearchList'.
#'
#' @export
#'

lipidSearchList <- function(lipidList, hitsList, allClasses) {
    # definition
    l <- list(lipidList = lipidList, hitsList = hitsList, allClasses = allClasses)
    class(l) <- "lipidSearchList"

    return(l)
}
