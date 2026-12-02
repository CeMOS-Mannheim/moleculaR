test_that("public functions remain exported with their Phase 6 signatures", {
    contract <- readRDS(testthat::test_path("..", "fixtures", "public-api.rds"))
    expect_setequal(getNamespaceExports("moleculaR"), names(contract))

    functions <- lapply(names(contract), function(name) {
        getExportedValue("moleculaR", name)
    })
    expect_true(all(vapply(functions, is.function, logical(1))))

    signatures <- setNames(lapply(functions, formals), names(contract))
    expect_identical(signatures, contract)
})
