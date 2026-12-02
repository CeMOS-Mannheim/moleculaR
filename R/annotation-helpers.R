# Read already filtered annotation masses for both Shiny and example export.
# Accept plain mz CSVs or METASPACE files with their two metadata rows.
.readVerifiedMasses <- function(path) {
    # Ordinary mz CSVs and METASPACE exports with two metadata rows are accepted.
    for (skip in c(0L, 2L)) {
        table <- tryCatch(utils::read.csv(path, skip = skip, check.names = FALSE), error = function(e) {
            NULL
        })
        if (is.null(table)) {
            next
        }
        column <- which(tolower(trimws(names(table))) == "mz")
        if (length(column) == 1L) {
            masses <- suppressWarnings(as.numeric(as.character(table[[column]])))
            .msiValidateMasses(masses)
            return(masses)
        }
    }
    stop("Annotations need a CSV column named mz, pre-filtered to your chosen FDR.")
}
