#' Initialize lipids search
#'
#' Organize a table returned by [loadSwissDB()] into canonical lipid groups,
#' alongside empty hit lists. Existing lipidGroup metadata are reused.
#'
#' @param swissdb 	The swiss lipids db as dataframe.
#' @return
#' an S3 object with three entreis; a list containing lipid entries
#' organized into lipid classes, an additional empty 'hitslist'
#' with the same structure and naming to store the search results and
#' a character verctor summarizing all lipid classes in the first entry.
#'
#' @export
#' @seealso [loadSwissDB()], [batchLipidSearch()]
#' @md
#'
initLipidSearch <- function(swissdb) {
    if (!is.data.frame(swissdb) || !"Abbreviation*" %in% names(swissdb)) {
        stop("swissdb must be a SwissLipids data frame; use loadSwissDB().")
    }
    allAbbrevs <- if ("lipidGroup" %in% names(swissdb)) {
        as.character(swissdb$lipidGroup)
    } else {
        ids <- if ("Lipid ID" %in% names(swissdb)) swissdb[["Lipid ID"]] else seq_len(nrow(swissdb))
        .swissSpeciesMetadata(swissdb[["Abbreviation*"]], ids)$lipidGroup
    }

    allGroups <- unique(allAbbrevs)
    swissList <- setNames(object = vector("list", length = length(allGroups)), nm = allGroups)
    lipidHits <- setNames(object = vector("list", length = length(allGroups)), nm = allGroups)

    for (i in allGroups) {
        swissList[[i]] <- swissdb[which(allAbbrevs == i), , drop = FALSE]
    }

    return(lipidSearchList(
        lipidList = swissList,
        hitsList = lipidHits,
        allClasses = allGroups
    ))
}
