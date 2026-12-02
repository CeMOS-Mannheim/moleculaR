# Compare candidate extraction and CPPMs against the preserved numeric 2020 table.
# No legacy spectral package or reference regeneration is needed.
# Rscript --vanilla docs/Cardinal-migration/validate-swisslipids-2026.R
.libPaths(c(file.path(getwd(), "renv/library/cardinal-migration"), .libPaths()))
Sys.setenv(RENV_CONFIG_AUTOLOADER_ENABLED = "FALSE")
pkgload::load_all(".", quiet = TRUE)
example <- readExampleData()
historical <- readRDS(system.file("extdata", "shiny-example", "swisslipids-species.rds", package = "moleculaR"))
current <- loadSwissDB()
groups <- c("LPA(x:x)", "LPC(x:x)", "LPE(x:x)", "LPG(x:x)", "LPI(x:x)", "LPS(x:x)",
    "PA(x:x)", "PC(x:x)", "PE(x:x)", "PG(x:x)", "PI(x:x)", "PS(x:x)")
extract <- function(database) {
    batchLipidSearch(example$msData, example$fwhmObj,
        sldb = database[database$lipidGroup %in% groups, , drop = FALSE],
        adduct = c("M+H", "M+Na", "M+K"), verifiedMasses = example$mtspc$mz,
        confirmedOnly = TRUE, verbose = FALSE)
}
previous <- extract(historical)
updated <- extract(current)
pointValues <- function(pattern) {
    metadata <- pattern$metaData[match(pattern$marks$idx, pattern$metaData$idx), ]
    data.frame(x = pattern$x, y = pattern$y, intensity = pattern$marks$intensity,
        mz = metadata$mzVals, lipidID = metadata$lipidID, adduct = metadata$adduct,
        lipidClass = metadata$lipidClass, numDoubleBonds = metadata$numDoubleBonds,
        row.names = NULL)
}
stopifnot(identical(pointValues(previous), pointValues(updated)))
selectGroup <- function(pattern, group) {
    switch(group,
        class = subsetAnalytes(pattern, lipidClass == "PC(x:x)"),
        ion = subsetAnalytes(pattern, adduct == "M+K"),
        saturation = subsetAnalytes(pattern, numDoubleBonds >= 2))
}
reports <- lapply(c("class", "ion", "saturation"), function(group) {
    before <- transformIntensity(filterDuplicates(selectGroup(previous, group)), method = "z-score")
    after <- transformIntensity(filterDuplicates(selectGroup(updated, group)), method = "z-score")
    warnings <- character()
    maps <- withCallingHandlers(list(
        old = probMap(before, bw = 2, seed = 1, verbose = FALSE),
        new = probMap(after, bw = 2, seed = 1, verbose = FALSE)
    ), warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
    })
    oldMap <- maps$old
    newMap <- maps$new
    densityDifference <- max(abs(oldMap$rhoMoi$v - newMap$rhoMoi$v), na.rm = TRUE)
    csrDifference <- max(abs(oldMap$rhoCsr$v - newMap$rhoCsr$v), na.rm = TRUE)
    sameHotspot <- identical(oldMap$hotspotMask, newMap$hotspotMask)
    sameColdspot <- identical(oldMap$coldspotMask, newMap$coldspotMask)
    stopifnot(densityDifference == 0, csrDifference == 0, sameHotspot, sameColdspot)
    data.frame(group = group, points = after$n, analytes = nrow(after$metaData),
        maxDensityDifference = densityDifference, maxCsrDifference = csrDifference,
        identicalHotspot = sameHotspot, identicalColdspot = sameColdspot,
        warningCount = length(warnings), warningMessages = paste(unique(warnings), collapse = " | "))
})
report <- do.call(rbind, reports)
utils::write.csv(report, "docs/Cardinal-migration/swisslipids-2026-cppm-comparison.csv", row.names = FALSE)
print(report)
cat("Full selected search: ", updated$n, " points; ", nrow(updated$metaData), " candidates.\n", sep = "")
