test_that("public functions remain exported with their Phase 6 signatures", {
    contract <- readRDS(testthat::test_path("..", "fixtures", "public-api.rds"))
    expect_setequal(getNamespaceExports("moleculaR"), c(names(contract), "aggregateSpectrum"))

    functions <- lapply(names(contract), function(name) {
        getExportedValue("moleculaR", name)
    })
    expect_true(all(vapply(functions, is.function, logical(1))))

    signatures <- setNames(lapply(functions, formals), names(contract))
    # ROI plotting adds named-only options after ..., preserving every original
    # argument/default and the original positional calling convention.
    expect_identical(as.pairlist(signatures$focusPlot[names(contract$focusPlot)]), contract$focusPlot)
    expect_identical(names(signatures$focusPlot)[seq_along(contract$focusPlot)], names(contract$focusPlot))
    expect_identical(signatures[names(signatures) != "focusPlot"], contract[names(contract) != "focusPlot"])
    expect_true(is.function(getExportedValue("moleculaR", "aggregateSpectrum")))
})
