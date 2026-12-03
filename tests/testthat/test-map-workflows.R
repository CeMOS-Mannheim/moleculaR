workflow_data <- function(arrays = TRUE) {
    coordinates <- expand.grid(x = 1:16, y = 1:12)
    first <- 1 + coordinates$x / 10 + coordinates$y +
        30 * (coordinates$x < 8 & coordinates$y > 5)
    second <- 2 + coordinates$x + coordinates$y^2 / 10 +
        20 * (coordinates$x > 9 & coordinates$y < 6)
    if (!arrays) {
        return(make_msi_experiment(c(100, 101), rbind(first, second), coordinates))
    }
    make_msi_arrays(rep(list(c(100, 101)), nrow(coordinates)),
        lapply(seq_len(nrow(coordinates)), function(i) c(first[i], second[i])), coordinates)
}

workflow_model <- function() fwhm(function(mz) rep(0.1, length(mz)))

workflow_values <- function(map) {
    # Constructors create incidental time/random IDs, including copied idx.1
    # metadata. Preserve all scientific fields and other annotation columns.
    list(
        fields = map[c("bw", "rhoMoi", "rhoCsr", "hotspotIm", "coldspotIm", "hotspotMask", "coldspotMask")],
        patterns = lapply(map[c("sppMoi", "csrMoi", "hotspotpp", "coldspotpp")], function(pattern) {
            list(x = pattern$x, y = pattern$y, intensity = pattern$marks$intensity,
                window = pattern$window,
                metadata = pattern$metaData[, !grepl("^idx([.][0-9]+)?$", names(pattern$metaData)), drop = FALSE])
        })
    )
}

test_that("MPM reproduces explicit single extraction and mapping for both native representations", {
    model <- workflow_model()
    for (arrays in c(TRUE, FALSE)) {
        x <- workflow_data(arrays)
        expected <- suppressWarnings(probMap(searchAnalyte(100, 0.1, x), seed = 1, verbose = FALSE))
        actual <- suppressWarnings(MPM(x, model, 100, seed = 1, verbose = FALSE))
        expect_s3_class(actual, "molProbMap")
        expect_identical(workflow_values(actual), workflow_values(expected))
        expect_identical(actual$bw, 2.25)
    }
})

test_that("MPM forwards extraction metadata, confirmation and mapping controls", {
    x <- workflow_data()
    model <- workflow_model()
    window <- createSpatialWindow(as.data.frame(Cardinal::coord(x)), plot = FALSE)
    reference <- searchAnalyte(101, 0.1, x)
    pattern <- searchAnalyte(100, 0.1, x, spwin = window, wMethod = "sum",
        verifiedMasses = 100, confirmedOnly = TRUE, metaData = list(label = "target"))
    expected <- suppressWarnings(probMap(pattern, reference = reference, bw = 1.5,
        pvalThreshold = 0.1, pvalCorrection = "none", seed = 3, verbose = FALSE))
    actual <- suppressWarnings(MPM(x, model, 100, spwin = window, wMethod = "sum",
        verifiedMasses = 100, confirmedOnly = TRUE, metaData = list(label = "target"),
        reference = reference, bw = 1.5, pvalThreshold = 0.1, pvalCorrection = "none",
        seed = 3, verbose = FALSE))
    expect_identical(workflow_values(actual), workflow_values(expected))
    expect_true(actual$sppMoi$metaData$mzConfirmed)
    expect_identical(actual$sppMoi$metaData$label, "target")
})

test_that("CPPM defaults deduplicate then standardize before collective mapping", {
    model <- workflow_model()
    masses <- c(101, 100, 101)
    for (arrays in c(TRUE, FALSE)) {
        x <- workflow_data(arrays)
        pattern <- batchAnalyteSearch(x, model, m = masses, verbose = FALSE)
        pattern <- transformIntensity(filterDuplicates(pattern), method = "z-score")
        expected <- suppressWarnings(probMap(pattern, seed = 1, verbose = FALSE))
        actual <- suppressWarnings(CPPM(x, model, masses, seed = 1, verbose = FALSE))
        expect_identical(workflow_values(actual), workflow_values(expected))
        expect_identical(actual$sppMoi$metaData$mzVals, c(101, 100))
        expect_true(all(actual$sppMoi$marks$intensity > 0 & actual$sppMoi$marks$intensity <= 1))
    }
})

test_that("CPPM can preserve raw intensities, duplicates and partially undetected panels", {
    x <- workflow_data()
    model <- workflow_model()
    masses <- c(100, 500, NA, 100)
    expected <- suppressWarnings(probMap(batchAnalyteSearch(x, model, m = masses, verbose = FALSE),
                                         bw = 2, seed = 1, verbose = FALSE))
    actual <- suppressWarnings(CPPM(x, model, masses, standardize = FALSE, deduplicate = FALSE,
                                    bw = 2, seed = 1, verbose = FALSE))
    expect_identical(workflow_values(actual), workflow_values(expected))
    expect_identical(actual$sppMoi$metaData$mzVals, c(100, 100))
    one <- suppressWarnings(CPPM(x, model, c(100, 500), seed = 1, verbose = FALSE))
    expect_identical(one$sppMoi$metaData$mzVals, 100)
})

test_that("workflow forwarding retains explicit automatic and fixed bandwidth semantics", {
    x <- workflow_data()
    model <- workflow_model()
    single <- searchAnalyte(100, 0.1, x)
    collective <- transformIntensity(filterDuplicates(batchAnalyteSearch(x, model, m = c(100, 101), verbose = FALSE)))
    for (options in list(list(bw = "auto"), list(bwMethod = "scott"),
                         list(bw = 1.5, bwMethod = "scott"))) {
        actual <- suppressWarnings(do.call(MPM, c(list(spData = x, fwhmObj = model, m = 100,
                                                     seed = 1, verbose = FALSE), options)))
        expected <- suppressWarnings(do.call(probMap, c(list(sppMoi = single, seed = 1, verbose = FALSE), options)))
        expect_identical(workflow_values(actual), workflow_values(expected))
        actual <- suppressWarnings(do.call(CPPM, c(list(spData = x, fwhmObj = model, m = c(100, 101),
                                                      seed = 1, verbose = FALSE), options)))
        expected <- suppressWarnings(do.call(probMap, c(list(sppMoi = collective, seed = 1, verbose = FALSE), options)))
        expect_identical(workflow_values(actual), workflow_values(expected))
    }
})

test_that("CPPM lipid queries preserve retained metadata and optional repeated annotations", {
    x <- workflow_data()
    model <- workflow_model()
    database <- data.frame(
        "Lipid ID" = c("first", "same-mass", "other"), "Formula (pH7.3)" = "C10H20",
        "Abbreviation*" = c("PC(30:0)", "PC(32:1)", "PE(34:2)"),
        numDoubleBond = 0:2, lipidGroup = c("PC(x:x)", "PC(x:x)", "PE(x:x)"),
        chainLength = c(30, 32, 34), "Exact m/z of [M+H]+" = c(100, 100, 101), check.names = FALSE
    )
    pattern <- batchLipidSearch(x, model, sldb = database, adduct = "M+H", verbose = FALSE)
    expected <- suppressWarnings(probMap(transformIntensity(filterDuplicates(pattern)), seed = 1, verbose = FALSE))
    actual <- suppressWarnings(CPPM(x, model, sldb = database, adduct = "M+H", seed = 1, verbose = FALSE))
    expect_identical(workflow_values(actual), workflow_values(expected))
    expect_identical(actual$sppMoi$metaData$lipidID, c("first", "other"))
    expect_identical(actual$sppMoi$metaData$adduct, c("M+H", "M+H"))
    all <- suppressWarnings(CPPM(x, model, sldb = database, adduct = "M+H", deduplicate = FALSE,
                                 standardize = FALSE, seed = 1, verbose = FALSE))
    expect_identical(all$sppMoi$metaData$lipidID, database[["Lipid ID"]])
})

test_that("CPPM reuses backed extraction caches without retaining standardized values in them", {
    path <- write_msi_pair(workflow_data(), tempfile(fileext = ".imzML"))
    x <- readMsi(path, verbose = FALSE)
    model <- workflow_model()
    cache <- new.env(parent = emptyenv())
    backend <- BiocParallel::SerialParam()
    raw <- suppressWarnings(CPPM(x, model, c(100, 101), standardize = FALSE,
                                 seed = 1, verbose = FALSE))
    first <- suppressWarnings(CPPM(x, model, c(100, 101), cache = cache, chunkSize = 64,
                                   BPPARAM = backend, seed = 1, verbose = FALSE))
    values <- cache$.moleculaR_ions$values
    local_mocked_bindings(.msiAggregateIons = function(...) stop("Re-read a cached spectrum"))
    second <- suppressWarnings(CPPM(x, model, c(100, 101), cache = cache, chunkSize = 64,
                                    BPPARAM = backend, seed = 1, verbose = FALSE))
    expect_identical(workflow_values(first), workflow_values(second))
    unscaled <- suppressWarnings(CPPM(x, model, c(100, 101), standardize = FALSE,
                                      cache = cache, chunkSize = 64, BPPARAM = backend,
                                      seed = 1, verbose = FALSE))
    expect_identical(workflow_values(unscaled), workflow_values(raw))
    expect_identical(cache$.moleculaR_ions$values, values)
    expect_true(methods::is(Cardinal::intensity(x), "matter"))
})

test_that("workflows reject empty queries and invalid options before attempting a map", {
    x <- workflow_data()
    model <- workflow_model()
    local_mocked_bindings(probMap = function(...) stop("Mapping should not run"))
    expect_error(MPM(x, model, 500, verbose = FALSE), "No analyte signal")
    expect_error(MPM(x, model, 100, confirmedOnly = TRUE, verifiedMasses = numeric(), verbose = FALSE), "No analyte signal")
    expect_error(CPPM(x, model, c(500, NA), verbose = FALSE), "No analyte signal")
    expect_error(CPPM(x, model, 100, confirmedOnly = TRUE, verifiedMasses = numeric(), verbose = FALSE), "No analyte signal")
    expect_error(CPPM(x, model, verbose = FALSE), "Supply either")
    expect_error(CPPM(x, model, 100, sldb = data.frame(), verbose = FALSE), "not both")
    expect_error(CPPM(x, model, 100, adduct = "M+H", verbose = FALSE), "only used with sldb")
    for (bad in list(NA, NULL, 1, c(TRUE, FALSE))) {
        expect_error(MPM(x, model, 100, verbose = bad), "verbose must")
        expect_error(CPPM(x, model, 100, verbose = bad), "verbose must")
        expect_error(CPPM(x, model, 100, standardize = bad, verbose = FALSE), "standardize must")
        expect_error(CPPM(x, model, 100, deduplicate = bad, verbose = FALSE), "deduplicate must")
    }
    for (bad in list(NA_real_, Inf, -1, 0, c(100, 101), "100")) {
        expect_error(MPM(x, model, bad, verbose = FALSE), "one positive finite")
    }
})

test_that("standardization errors identify constant and singleton analytes and allow opt-out", {
    coordinates <- expand.grid(x = 1:16, y = 1:12)
    n <- nrow(coordinates)
    for (signal in list(rep(1, n), c(1, rep(0, n - 1)))) {
        x <- make_msi_arrays(rep(list(100), n), as.list(signal), coordinates)
        expect_error(CPPM(x, workflow_model(), 100, verbose = FALSE), "standardize = FALSE")
        expect_s3_class(suppressWarnings(CPPM(x, workflow_model(), 100, standardize = FALSE,
                                              seed = 1, verbose = FALSE)), "molProbMap")
    }
})

test_that("workflow cat signposts describe enabled and disabled steps and can be silenced", {
    x <- workflow_data()
    model <- workflow_model()
    text <- capture.output(suppressWarnings(result <- MPM(x, model, 100, seed = 1)))
    expect_match(paste(text, collapse = " "), "MPM 1/3.*FWHM.*MPM 2/3.*Extracting.*MPM 3/3.*Calculating.*Complete")
    text <- capture.output(suppressWarnings(result <- CPPM(x, model, c(100, 101, 100), seed = 1)))
    expect_match(paste(text, collapse = " "), "CPPM 1/4.*shared batch.*CPPM 2/4.*Removing.*CPPM 3/4.*Standardizing.*CPPM 4/4.*Calculating.*Complete")
    expect_output(suppressWarnings(MPM(x, model, 100, seed = 1, verbose = FALSE)), NA)
    expect_output(suppressWarnings(CPPM(x, model, c(100, 101), seed = 1, verbose = FALSE)), NA)
    text <- capture.output(suppressWarnings(CPPM(x, model, c(100, 101), standardize = FALSE,
                                                deduplicate = FALSE, seed = 1)))
    expect_true(any(grepl("deduplicate = FALSE", text, fixed = TRUE)))
    expect_true(any(grepl("standardize = FALSE", text, fixed = TRUE)))
})
