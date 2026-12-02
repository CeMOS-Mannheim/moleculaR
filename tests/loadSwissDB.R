library(moleculaR)

expectError <- function(expression, pattern) {
      error <- tryCatch(force(expression), error = identity)
      stopifnot(inherits(error, "error"), grepl(pattern, conditionMessage(error)))
}
writeSwiss <- function(table, path = tempfile(fileext = ".tsv")) {
      utils::write.table(table, path, sep = "\t", row.names = FALSE,
                        quote = FALSE, na = "", fileEncoding = "UTF-8")
      path
}

# The installed default and explicit paths preserve the search-table contract.
path <- system.file("extdata", "swisslipids-speciesOnly-dec2026.tsv",
                    package = "moleculaR", mustWork = TRUE)
database <- loadSwissDB()
stopifnot(identical(database, loadSwissDB(path)), nrow(database) == 10319L,
          all(database$Level == "Species"), !anyDuplicated(names(database)),
          all(nzchar(trimws(database[["Abbreviation*"]]))),
          attr(database, "swisslipids")$source == basename(path))
provenance <- utils::read.csv(system.file("extdata", "swisslipids-dec2026-provenance.csv",
                                         package = "moleculaR", mustWork = TRUE))
stopifnot(unname(tools::md5sum(path)) == provenance$filteredMd5)
old <- loadSwissDB(system.file("extdata", "swisslipids-speciesOnly-sep2020.tsv",
                               package = "moleculaR", mustWork = TRUE))
searchColumns <- c("Lipid ID", "Formula (pH7.3)", "Abbreviation*", "numDoubleBond",
                   "lipidGroup", "chainLength", "Exact m/z of [M-H]-",
                   "Exact m/z of [M+H]+", "Exact m/z of [M+Na]+", "Exact m/z of [M+K]+")
stopifnot(all(vapply(searchColumns, function(name) identical(database[[name]], old[[name]]),
                    logical(1))))

# Raw filtering handles blank abbreviations, aliases, prefixes and header spaces.
table <- data.frame(
      "Lipid ID" = paste0("test-", 1:7),
      Level = c("Species", "Molecular subspecies", rep("Species", 5)),
      "Abbreviation*" = c("PC(34:1)", "PC(16:0_18:1)", "", "  ",
                          "BMP(34:1) | LBPA(34:1)", "PC(O-34:1)", NA),
      "Formula (pH7.3)" = "formula", Name = 'a "quoted" lipid',
      "Exact m/z of [M-H]-" = c(1:5, NA, 7),
      "Exact m/z of [M+H]+" = 11:17, "Exact m/z of [M+Na]+" = 21:27,
      "Exact m/z of [M+K]+ " = 31:37,
      check.names = FALSE, stringsAsFactors = FALSE
)
rawPath <- writeSwiss(table)
checksum <- tools::md5sum(rawPath)
loaded <- loadSwissDB(rawPath)
stopifnot(identical(loaded[["Lipid ID"]], c("test-1", "test-5", "test-6")),
          identical(loaded$numDoubleBond, c(1L, 1L, 1L)),
          identical(loaded$chainLength, c(34L, 34L, 34L)),
          identical(loaded$lipidGroup, c("PC(x:x)", "BMP(x:x)", "PC(O-x:x)")),
          loaded[["Abbreviation*"]][2] == "BMP(34:1) | LBPA(34:1)",
          identical(loaded[["Exact m/z of [M+K]+"]], c(31L, 35L, 36L)),
          is.na(loaded[["Exact m/z of [M-H]-"]][3]),
          all(loaded$Name == 'a "quoted" lipid'),
          attr(loaded, "swisslipids")$excludedBlankAbbreviation == 3L,
          identical(tools::md5sum(rawPath), checksum))
reordered <- loadSwissDB(writeSwiss(table[, rev(names(table))]))
stopifnot(identical(reordered[["Lipid ID"]], loaded[["Lipid ID"]]))

# Prepared and compressed tables reload without stale or duplicated metadata.
prepared <- loaded
prepared$numDoubleBond <- -1L
prepared$lipidGroup <- "stale"
prepared$chainLength <- -1L
reloaded <- loadSwissDB(writeSwiss(prepared))
stopifnot(identical(lapply(reloaded, identity), lapply(loaded, identity)))
compressedPath <- tempfile(fileext = ".tsv.gz")
connection <- gzfile(compressedPath, "wt")
utils::write.table(table, connection, sep = "\t", row.names = FALSE, quote = FALSE, na = "")
close(connection)
stopifnot(identical(lapply(loadSwissDB(compressedPath), identity), lapply(loaded, identity)))

# Invalid UTF-8 in excluded records cannot hide subsequent eligible records.
header <- "Lipid ID\tLevel\tAbbreviation*\tName\n"
invalidPath <- tempfile(fileext = ".tsv")
writeBin(c(charToRaw(paste0(header, "one\tSpecies\tPC(34:1)\tvalid\n")),
           charToRaw("discard\tIsomeric subspecies\t\t"), as.raw(0xdf), as.raw(10),
           charToRaw("two\tSpecies\tPE(36:2)\tvalid\n")), invalidPath)
valid <- loadSwissDB(invalidPath)
stopifnot(identical(valid[["Lipid ID"]], c("one", "two")),
          attr(valid, "swisslipids")$invalidUtf8Discarded == 1L)
writeBin(c(charToRaw(paste0(header, "bad-id\tSpecies\tPC(34:1)\t")),
           as.raw(0xdf), as.raw(10)), invalidPath)
expectError(loadSwissDB(invalidPath), "UTF-8.*bad-id")

# Invalid input fails explicitly, while an empty filtered table remains usable.
for (bad in list(NA_character_, character(), tempfile(), tempdir())) {
      expectError(loadSwissDB(bad), "path must")
}
writeLines("Name\tAbbreviation*", invalidPath)
expectError(loadSwissDB(invalidPath), "include Lipid ID, Level")
duplicate <- table
duplicate[["Exact m/z of [M+K]+"]] <- duplicate[["Exact m/z of [M+K]+ "]]
expectError(loadSwissDB(writeSwiss(duplicate)), "headers must be unique")
unsupported <- table[1, ]
unsupported[["Abbreviation*"]] <- "PC(16:0/18:1)"
expectError(loadSwissDB(writeSwiss(unsupported)), "Unsupported.*test-1")
unsupported[["Abbreviation*"]] <- "BMP(34:1) | LBPA(36:2)"
expectError(loadSwissDB(writeSwiss(unsupported)), "disagree.*test-1")
empty <- loadSwissDB(writeSwiss(table[FALSE, ]))
stopifnot(nrow(empty) == 0L, identical(empty$numDoubleBond, integer()),
          is.numeric(empty[["Exact m/z of [M+K]+"]]))
