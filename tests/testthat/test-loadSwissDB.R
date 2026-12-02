swiss_table <- function() {
    data.frame(
        "Lipid ID" = paste0("test-", 1:6),
        Level = c("Species", "Molecular subspecies", "Species", "Species", "Species", "Species"),
        "Abbreviation*" = c("PC(34:1)", "PC(16:0_18:1)", "", "  ", "BMP(34:1) | LBPA(34:1)", "PC(O-34:1)"),
        "Formula (pH7.3)" = "formula", "Name" = 'a "quoted" lipid',
        "Exact m/z of [M-H]-" = c(1, 2, 3, 4, 5, NA),
        "Exact m/z of [M+H]+" = 11:16,
        "Exact m/z of [M+Na]+" = 21:26,
        "Exact m/z of [M+K]+ " = 31:36,
        check.names = FALSE, stringsAsFactors = FALSE
    )
}

write_swiss <- function(table, path = tempfile(fileext = ".tsv")) {
    utils::write.table(table, path, sep = "\t", row.names = FALSE, quote = FALSE, na = "", fileEncoding = "UTF-8")
    path
}

test_that("the bundled December snapshot is the explicit-path-compatible default", {
    path <- system.file("extdata", "swisslipids-speciesOnly-dec2026.tsv", package = "moleculaR", mustWork = TRUE)
    database <- loadSwissDB()
    expect_identical(database, loadSwissDB(path))
    expect_identical(nrow(database), 10319L)
    expect_true(all(database$Level == "Species"))
    expect_true(all(nzchar(trimws(database[["Abbreviation*"]]))))
    expect_true("MetaNetX" %in% names(database))
    expect_false(anyDuplicated(names(database)) > 0)
    expect_true(all(.shinyLipidColumns() %in% names(database)))
    expect_identical(attr(database, "swisslipids")$source, basename(path))
    expect_equal(length(.msiLipidQueries(database, "M+K")$mz), nrow(database))
    provenance <- utils::read.csv(system.file("extdata", "swisslipids-dec2026-provenance.csv", package = "moleculaR"))
    expect_identical(unname(tools::md5sum(path)), provenance$filteredMd5)
    expect_equal(provenance$rowsRead, 779257)
    expect_equal(provenance$blankAbbreviationsRemoved, 28)
    expect_equal(provenance$invalidUtf8Discarded, 1)
})

test_that("Species filtering, aliases, prefixes and adduct headers produce usable metadata", {
    path <- write_swiss(swiss_table())
    original <- tools::md5sum(path)
    database <- loadSwissDB(path)
    expect_identical(database[["Lipid ID"]], c("test-1", "test-5", "test-6"))
    expect_identical(database$numDoubleBond, c(1L, 1L, 1L))
    expect_identical(database$chainLength, c(34L, 34L, 34L))
    expect_identical(database$lipidGroup, c("PC(x:x)", "BMP(x:x)", "PC(O-x:x)"))
    expect_identical(database[["Abbreviation*"]][2], "BMP(34:1) | LBPA(34:1)")
    expect_true("Exact m/z of [M+K]+" %in% names(database))
    expect_true(is.na(database[["Exact m/z of [M-H]-"]][3]))
    expect_identical(database$Name, rep('a "quoted" lipid', 3))
    info <- attr(database, "swisslipids")
    expect_equal(info$rowsRead, 6)
    expect_equal(info$speciesRows, 5)
    expect_equal(info$excludedBlankAbbreviation, 2)
    expect_equal(info$rowsRetained, 3)
    expect_identical(tools::md5sum(path), original)
    expect_equal(.msiLipidQueries(database, "M+K")$mz, c(31, 35, 36))
    # Header column positions may change without changing selection semantics.
    reordered <- swiss_table()[, rev(names(swiss_table()))]
    expect_identical(loadSwissDB(write_swiss(reordered))[["Lipid ID"]], database[["Lipid ID"]])
})

test_that("prepared and compressed tables reload without duplicating derived fields", {
    database <- loadSwissDB(write_swiss(swiss_table()))
    again <- loadSwissDB(write_swiss(database))
    expect_identical(lapply(again, identity), lapply(database, identity))
    database$numDoubleBond <- -1L
    database$lipidGroup <- "stale"
    database$chainLength <- -1L
    repaired <- loadSwissDB(write_swiss(database))
    expect_identical(repaired$numDoubleBond, c(1L, 1L, 1L))
    expect_identical(repaired$lipidGroup, c("PC(x:x)", "BMP(x:x)", "PC(O-x:x)"))
    expect_false(anyDuplicated(names(repaired)) > 0)
    path <- tempfile(fileext = ".tsv.gz")
    connection <- gzfile(path, "wt")
    utils::write.table(swiss_table(), connection, sep = "\t", row.names = FALSE, quote = FALSE)
    close(connection)
    expect_identical(lapply(loadSwissDB(path), identity), lapply(again, identity))
})

test_that("discarded invalid text cannot truncate later Species records", {
    path <- tempfile(fileext = ".tsv")
    header <- "Lipid ID\tLevel\tAbbreviation*\tName\n"
    valid <- "one\tSpecies\tPC(34:1)\tvalid\n"
    invalid <- c(charToRaw("discard\tIsomeric subspecies\t\t"), as.raw(0xdf), as.raw(10))
    tail <- charToRaw("two\tSpecies\tPE(36:2)\tvalid\n")
    writeBin(c(charToRaw(paste0(header, valid)), invalid, tail), path)
    database <- loadSwissDB(path)
    expect_identical(database[["Lipid ID"]], c("one", "two"))
    expect_equal(attr(database, "swisslipids")$invalidUtf8Discarded, 1)
    # Force chunk boundaries around the malformed record as well.
    expect_identical(.readSwissSpecies(path, chunkSize = 1)$data[["Lipid ID"]], c("one", "two"))
    invalidSpecies <- c(charToRaw(header), charToRaw("bad-id\tSpecies\tPC(34:1)\t"), as.raw(0xdf), as.raw(10))
    writeBin(invalidSpecies, path)
    expect_error(loadSwissDB(path), "UTF-8.*bad-id")
})

test_that("malformed headers, unsupported shorthand and conflicting aliases fail explicitly", {
    for (path in list(NA_character_, character(), "missing-swisslipids-file.tsv", tempdir())) {
        expect_error(loadSwissDB(path), "path must")
    }
    path <- tempfile(fileext = ".tsv")
    writeLines("Name\tAbbreviation*", path)
    expect_error(loadSwissDB(path), "include Lipid ID, Level")
    table <- swiss_table()
    table[["Exact m/z of [M+K]+"]] <- table[["Exact m/z of [M+K]+ "]]
    expect_error(loadSwissDB(write_swiss(table)), "headers must be unique")
    table <- swiss_table()[1, ]
    table[["Abbreviation*"]] <- "PC(16:0/18:1)"
    expect_error(loadSwissDB(write_swiss(table)), "Unsupported.*test-1")
    table[["Abbreviation*"]] <- "BMP(34:1) | LBPA(36:2)"
    expect_error(loadSwissDB(write_swiss(table)), "disagree.*test-1")
    table <- swiss_table()[FALSE, ]
    empty <- loadSwissDB(write_swiss(table))
    expect_equal(nrow(empty), 0)
    expect_identical(empty$numDoubleBond, integer())
    expect_true(is.numeric(empty[["Exact m/z of [M+K]+"]]))
})

test_that("the old source and cached reference remain readable with quantified grouping differences", {
    oldPath <- system.file("extdata", "swisslipids-speciesOnly-sep2020.tsv", package = "moleculaR", mustWork = TRUE)
    old <- loadSwissDB(oldPath)
    current <- loadSwissDB()
    reference <- readRDS(system.file("extdata", "shiny-example", "swisslipids-species.rds", package = "moleculaR"))
    expect_identical(unname(tools::md5sum(oldPath)), "f49c82ec15d98fce2a78ea7698007537")
    expect_identical(current[["Lipid ID"]], old[["Lipid ID"]])
    for (column in setdiff(.shinyLipidColumns(), "lipidGroup")) {
        expect_identical(current[[column]], reference[[column]])
        expect_identical(old[[column]], reference[[column]])
    }
    changed <- current$lipidGroup != reference$lipidGroup
    expect_equal(sum(changed), 380)
    expect_true(all(current$lipidGroup[changed] == "BMP(x:x)"))
    expect_identical(old$lipidGroup, current$lipidGroup)
})

test_that("lipid organization and live example defaults use the current canonical table", {
    database <- loadSwissDB(write_swiss(swiss_table()))
    organized <- initLipidSearch(database)
    expect_s3_class(organized, "lipidSearchList")
    expect_identical(organized$allClasses, c("PC(x:x)", "BMP(x:x)", "PC(O-x:x)"))
    expect_equal(nrow(organized$lipidList[["BMP(x:x)"]]), 1)
    unprepared <- database[, setdiff(names(database), c("numDoubleBond", "lipidGroup", "chainLength")), drop = FALSE]
    expect_identical(initLipidSearch(unprepared)$allClasses, organized$allClasses)
    example <- readExampleData()
    expect_equal(example$sldb, loadSwissDB())
    expect_identical(example$databaseInfo, attr(example$sldb, "swisslipids"))
})
