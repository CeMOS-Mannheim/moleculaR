# Reproduce the December 2026 bundled table from the user-provided raw download.
# Rscript --vanilla docs/Cardinal-migration/prepare-swisslipids-2026.R
# The raw download and all September 2020/reference assets remain unchanged.
.libPaths(c(file.path(getwd(), "renv/library/cardinal-migration"), .libPaths()))
Sys.setenv(RENV_CONFIG_AUTOLOADER_ENABLED = "FALSE")
pkgload::load_all(".", quiet = TRUE)

input <- "data-external/lipids.tsv"
output <- "inst/extdata/swisslipids-speciesOnly-dec2026.tsv"
oldPath <- "inst/extdata/swisslipids-speciesOnly-sep2020.tsv"
original <- tools::md5sum(c(input, oldPath))
allocationLog <- "renv/local/swisslipids-import-allocations.txt"
Rprofmem(allocationLog)
elapsed <- system.time(sldb <- loadSwissDB(input))
Rprofmem(NULL)
counts <- attr(sldb, "swisslipids")
stopifnot(
    nrow(sldb) == 10319L, counts$speciesRows == 10347L,
    counts$excludedBlankAbbreviation == 28L, counts$invalidUtf8Discarded == 1L
)

# Save the function's complete prepared result. The public loader recomputes
# existing derived columns on reload, so this TSV remains idempotent.
staged <- tempfile("swisslipids-", tmpdir = "renv/local", fileext = ".tsv")
utils::write.table(sldb, staged,
    sep = "\t", row.names = FALSE, quote = FALSE,
    na = "", fileEncoding = "UTF-8"
)
if (file.exists(output)) {
    if (!identical(unname(tools::md5sum(output)), unname(tools::md5sum(staged)))) {
        stop("The dated bundled snapshot already exists with different contents.")
    }
    unlink(staged)
} else if (!file.rename(staged, output)) {
    stop("Could not publish the prepared SwissLipids snapshot.")
}
reloaded <- loadSwissDB(output)
stopifnot(identical(lapply(sldb, identity), lapply(reloaded, identity)))
stopifnot(identical(tools::md5sum(c(input, oldPath)), original))

# Compare using the actual pre-update parser without changing frozen sources.
legacy <- new.env(parent = globalenv())
legacyCode <- system2("git", c("show", "79c5b03:R/loadSwissDB.R"), stdout = TRUE)
eval(parse(text = legacyCode), legacy)
previous <- legacy$loadSwissDB(oldPath)
stopifnot(identical(sldb[["Lipid ID"]], previous[["Lipid ID"]]))
comparison <- lapply(intersect(names(previous), names(sldb)), function(column) {
    before <- previous[[column]]
    after <- sldb[[column]]
    same <- (is.na(before) & is.na(after)) | (!is.na(before) & !is.na(after) & before == after)
    data.frame(
        column = column, changedRows = sum(!same),
        maxAbsoluteDifference = if (is.numeric(before) && is.numeric(after)) {
            max(abs(before - after), na.rm = TRUE)
        } else {
            NA_real_
        }
    )
})
comparison <- do.call(rbind, comparison)
utils::write.csv(comparison, "docs/Cardinal-migration/swisslipids-2026-comparison.csv", row.names = FALSE)

# Read all level counts independently, including entries whose Level is empty.
source <- file(input, "rb")
invisible(readLines(source, n = 1L, warn = FALSE))
levelCounts <- integer()
repeat {
    lines <- readLines(source, n = 10000L, warn = FALSE)
    if (!length(lines)) break
    lines <- lines[nzchar(lines)]
    level <- sub("^[^\t]*\t([^\t]*).*", "\\1", lines, useBytes = TRUE)
    level[!nzchar(level)] <- "(unspecified)"
    countsHere <- table(level)
    for (name in names(countsHere)) {
        if (!name %in% names(levelCounts)) levelCounts[name] <- 0L
        levelCounts[name] <- levelCounts[name] + countsHere[[name]]
    }
}
close(source)
stopifnot(sum(levelCounts) == counts$rowsRead)
utils::write.csv(data.frame(level = names(levelCounts), rows = as.integer(levelCounts)),
    "inst/extdata/swisslipids-dec2026-level-counts.csv",
    row.names = FALSE
)
allocations <- readLines(allocationLog, warn = FALSE)
allocations <- as.numeric(sub(" .*", "", allocations[grepl("^[0-9]+ ", allocations)]))
provenance <- data.frame(
    snapshot = "User-provided December 2026 download; provider release not independently verified",
    rawFile = basename(input), rawBytes = file.size(input), rawMd5 = unname(original[1]),
    filteredFile = basename(output), filteredBytes = file.size(output),
    filteredMd5 = unname(tools::md5sum(output)), previousFile = basename(oldPath),
    previousMd5 = unname(original[2]), rowsRead = counts$rowsRead,
    speciesRows = counts$speciesRows, blankAbbreviationsRemoved = counts$excludedBlankAbbreviation,
    retainedRows = nrow(sldb), invalidUtf8Discarded = counts$invalidUtf8Discarded,
    sameSpeciesIdsAndOrder = TRUE, canonicalBmpGroupsCorrected = sum(comparison$changedRows[comparison$column == "lipidGroup"]),
    importElapsedSeconds = round(unname(elapsed["elapsed"]), 3),
    maxRecordedAllocationBytes = max(allocations)
)
utils::write.csv(provenance, "inst/extdata/swisslipids-dec2026-provenance.csv", row.names = FALSE)
print(provenance)
print(comparison[comparison$changedRows != 0, ])
cat("The allocation figure is one Rprofmem allocation, not peak resident memory.\n")
