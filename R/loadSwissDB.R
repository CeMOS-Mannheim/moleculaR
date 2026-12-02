#' Load the bundled or a downloaded SwissLipids species database
#'
#' Load the filtered December 2026 download bundled with moleculaR, or prepare
#' another SwissLipids TSV. Supply the returned table as `sldb` to
#' [batchLipidSearch()] for lipid searches and collective projection probability
#' maps (CPPMs).
#'
#' @param path Optional path to a raw or previously filtered SwissLipids TSV
#'   (also accepts gzip-compressed TSVs). NULL loads the bundled
#'   `swisslipids-speciesOnly-dec2026.tsv`. No download is performed.
#'
#' @details
#' ## Why filter to Species?
#' SwissLipids describes lipids at several structural resolutions. **Species**
#' represents summed chain composition: `PC(34:1)` describes a phosphatidylcholine
#' with 34 carbons and one double bond across its fatty-acyl chains. Molecular
#' subspecies identify individual chains, for example `PC(16:0_18:1)`; structural
#' subspecies add chain positions, such as `PC(16:0/18:1)`; isomeric subspecies
#' add details such as double-bond positions and geometry.
#'
#' moleculaR's lipid search uses precursor m/z values and FWHM-based intervals.
#' These alone do not establish the individual chains, positions or stereochemistry.
#' Keeping Species rows reduces redundant structural candidates at the same
#' precursor mass. The filter selects existing Species records; it does not merge
#' descendants, deduplicate masses or establish a unique lipid identification.
#' Isobaric species and ambiguity between classes can remain.
#'
#' ## Why require an abbreviation?
#' The current metadata parser uses `Abbreviation*` to derive `numDoubleBond`,
#' `lipidGroup` and `chainLength`. For `PC(34:1)` these are 1, `PC(x:x)` and 34.
#' Missing, empty or whitespace-only abbreviations are excluded. This is a parser
#' requirement; excluded entries may still be chemically valid and mass-searchable
#' with different metadata handling.
#'
#' Multiple aliases, such as `BMP(34:1) | LBPA(34:1)`, are retained in the original
#' column. The first alias supplies the canonical group (`BMP(x:x)`); all aliases
#' must agree on chain composition. Unsupported or inconsistent shorthand raises
#' an error with the affected Lipid IDs instead of silently assigning metadata.
#'
#' ## Import and bundled snapshots
#' Raw files are scanned in bounded line chunks and only eligible Species rows
#' are parsed into a table. Retained rows must be UTF-8. Invalid text in discarded
#' records cannot truncate the import. Header whitespace is trimmed, including
#' trailing spaces in adduct-column names. All source columns and their row order
#' are retained. The three derived columns are recomputed, so saving and reloading
#' a prepared table does not duplicate them. Empty numeric fields remain NA.
#'
#' December 2026 refers to the user-provided download date, not an independently
#' verified provider release date. Source checksums and filter counts are packaged
#' beside the table. The September 2020 TSV remains available as
#' `swisslipids-speciesOnly-sep2020.tsv` for reference. Its original cached example
#' metadata are preserved separately; current defaults use this loader.
#'
#' @return A data frame of Species rows with an abbreviation, all source columns,
#'   and `numDoubleBond`, `lipidGroup`, `chainLength`. The `swisslipids` attribute
#'   records the source basename, rows scanned, Species rows, blank abbreviations
#'   excluded, rows retained and invalid UTF-8 records discarded before parsing.
#'
#' @examples
#' sldb <- loadSwissDB()
#' nrow(sldb)
#' head(sldb[, c("Lipid ID", "Abbreviation*", "lipidGroup")])
#' attr(sldb, "swisslipids")
#' # A separately downloaded raw TSV:
#' # sldb <- loadSwissDB("data-external/lipids.tsv")
#' # Preserved historical source; grouping uses the current parser:
#' oldPath <- system.file("extdata", "swisslipids-speciesOnly-sep2020.tsv",
#'     package = "moleculaR", mustWork = TRUE
#' )
#' oldSldb <- loadSwissDB(oldPath)
#'
#' @seealso [batchLipidSearch()], [subsetAnalytes()], [transformIntensity()],
#'   [probMap()], [readExampleData()]
#' @references
#' Aimo et al. (2015). The SwissLipids knowledgebase for lipid biology.
#' *Bioinformatics* 31:2860-2866. <https://doi.org/10.1093/bioinformatics/btv285>.
#' @md
#' @export
loadSwissDB <- function(path = NULL) {
    if (is.null(path)) {
        path <- system.file("extdata", "swisslipids-speciesOnly-dec2026.tsv",
            package = "moleculaR", mustWork = TRUE
        )
    }
    if (!is.character(path) || length(path) != 1L || is.na(path) ||
        !file.exists(path) || isTRUE(file.info(path)$isdir)) {
        stop("path must name an existing SwissLipids TSV file.")
    }
    imported <- .readSwissSpecies(path)
    sldb <- imported$data
    metadata <- .swissSpeciesMetadata(sldb[["Abbreviation*"]], sldb[["Lipid ID"]])
    # Replace pre-existing derived fields instead of appending duplicate columns.
    sldb[names(metadata)] <- metadata
    attr(sldb, "swisslipids") <- c(list(source = basename(path)), imported$counts)
    sldb
}

# Inspect ASCII TSV fields before decoding retained rows. Binary connections
# keep a malformed discarded record from terminating the rest of a raw import.
.readSwissSpecies <- function(path, chunkSize = 10000L) {
    connection <- if (grepl("[.]gz$", path, ignore.case = TRUE)) gzfile(path, "rb") else file(path, "rb")
    on.exit(close(connection))
    header <- readLines(connection, n = 1L, warn = FALSE)
    if (!length(header) || !validUTF8(header)) {
        stop("SwissLipids needs a valid UTF-8 TSV header.")
    }
    header <- sub("^\xef\xbb\xbf", "", header, useBytes = TRUE)
    columns <- trimws(strsplit(header, "\t", fixed = TRUE, useBytes = TRUE)[[1]])
    required <- c("Lipid ID", "Level", "Abbreviation*")
    if (!all(required %in% columns) || anyDuplicated(columns) || any(!nzchar(columns))) {
        stop("SwissLipids headers must be unique and include Lipid ID, Level and Abbreviation*.")
    }
    field <- function(lines, name) {
        pattern <- sprintf("^(?:[^\t]*\t){%d}([^\t]*).*", match(name, columns) - 1L)
        sub(pattern, "\\1", lines, perl = TRUE, useBytes = TRUE)
    }
    counts <- list(
        rowsRead = 0L, speciesRows = 0L, excludedBlankAbbreviation = 0L,
        rowsRetained = 0L, invalidUtf8Discarded = 0L
    )
    retained <- list()
    repeat {
        lines <- readLines(connection, n = chunkSize, warn = FALSE)
        if (!length(lines)) break
        lines <- lines[nzchar(lines)]
        species <- field(lines, "Level") == "Species"
        abbreviation <- field(lines, "Abbreviation*")
        eligible <- species & !abbreviation %in% c("", "NA") & nzchar(trimws(abbreviation))
        invalid <- !validUTF8(lines)
        if (any(invalid & eligible)) {
            stop(
                "Retained Species rows must be UTF-8; check Lipid IDs: ",
                paste(head(field(lines[invalid & eligible], "Lipid ID"), 5L), collapse = ", ")
            )
        }
        counts$rowsRead <- counts$rowsRead + length(lines)
        counts$speciesRows <- counts$speciesRows + sum(species)
        counts$excludedBlankAbbreviation <- counts$excludedBlankAbbreviation + sum(species & !eligible)
        counts$rowsRetained <- counts$rowsRetained + sum(eligible)
        counts$invalidUtf8Discarded <- counts$invalidUtf8Discarded + sum(invalid & !eligible)
        if (any(eligible)) retained[[length(retained) + 1L]] <- lines[eligible]
    }
    text <- c(paste(columns, collapse = "\t"), unlist(retained, use.names = FALSE))
    data <- utils::read.delim(
        text = paste(text, collapse = "\n"),
        quote = "", comment.char = "", check.names = FALSE, stringsAsFactors = FALSE,
        na.strings = "NA", fill = FALSE, encoding = "UTF-8"
    )
    # Keep an empty filtered table usable by the same search-column checks.
    if (!nrow(data)) {
        for (name in columns[grepl("^Exact m/z of ", columns)]) data[[name]] <- numeric()
    }
    list(data = data, counts = counts)
}

# Parse sum composition once per alias. Aliases preserve their original display
# text; the first supplies a canonical class and all must agree on composition.
.swissSpeciesMetadata <- function(abbreviations, ids) {
    result <- lapply(seq_along(abbreviations), function(i) {
        aliases <- trimws(strsplit(abbreviations[i], "|", fixed = TRUE)[[1]])
        pattern <- "^([^()]+)\\(([A-Za-z-]*)([0-9]+):([0-9]+)\\)$"
        matched <- regmatches(aliases, regexec(pattern, aliases))
        if (any(lengths(matched) != 5L)) {
            stop("Unsupported Species abbreviation for ", ids[i], ": ", abbreviations[i])
        }
        compositions <- vapply(matched, function(parts) paste(parts[3:5], collapse = ":"), "")
        if (length(unique(compositions)) != 1L) {
            stop("Species aliases disagree on chain composition for ", ids[i], ".")
        }
        parts <- matched[[1]]
        list(
            numDoubleBond = as.integer(parts[5]), lipidGroup = paste0(parts[2], "(", parts[3], "x:x)"),
            chainLength = as.integer(parts[4])
        )
    })
    data.frame(
        numDoubleBond = vapply(result, `[[`, integer(1), "numDoubleBond"),
        lipidGroup = vapply(result, `[[`, "", "lipidGroup"),
        chainLength = vapply(result, `[[`, integer(1), "chainLength"),
        stringsAsFactors = FALSE
    )
}
