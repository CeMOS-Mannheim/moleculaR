test_that("public functions remain exported with their Phase 6 signatures", {
    contract <- readRDS(testthat::test_path("..", "fixtures", "public-api.rds"))
    expect_setequal(getNamespaceExports("moleculaR"), c(names(contract), "aggregateSpectrum", "MPM", "CPPM", "binByFwhm"))

    functions <- lapply(names(contract), function(name) {
        getExportedValue("moleculaR", name)
    })
    expect_true(all(vapply(functions, is.function, logical(1))))

    signatures <- setNames(lapply(functions, formals), names(contract))
    # Model-based widths may now be omitted; other positional arguments remain.
    expectedFocus <- contract$focusPlot
    expectedFocus["fwhm"] <- list(NULL)
    expect_identical(as.pairlist(signatures$focusPlot[names(contract$focusPlot)]), as.pairlist(expectedFocus))
    expect_identical(names(signatures$focusPlot)[seq_along(contract$focusPlot)], names(contract$focusPlot))
    # The SwissLipids loader now defaults to the dated bundled snapshot, while
    # retaining the original path argument for explicit raw/historical input.
    expect_identical(signatures$loadSwissDB, pairlist(path = NULL))
    # The fixed-bandwidth default is an intentional scientific behavior change;
    # retain every other formal and the frozen historical API fixture.
    expectedProbMap <- contract$probMap
    expectedProbMap$bw <- 2.25
    expect_identical(signatures$probMap, expectedProbMap)
    # Current visualizations intentionally default to viridis. Preserve every
    # other argument and the historical signature fixture for both helpers.
    for (name in c("plotImg", "plotAnalyte")) {
        expectedPlot <- contract[[name]]
        expectedPlot$colourPal <- "viridis"
        expect_identical(signatures[[name]], expectedPlot)
    }
    unchanged <- setdiff(names(signatures), c("focusPlot", "loadSwissDB", "probMap", "plotImg", "plotAnalyte"))
    expect_identical(signatures[unchanged], contract[unchanged])
    expect_true(is.function(getExportedValue("moleculaR", "aggregateSpectrum")))
})
