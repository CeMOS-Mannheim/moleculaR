test_that("FWHM binning gives both Cardinal layouts the same shared sum grid", {
    masses <- c(100, 100.02, 100.08)
    signal <- cbind(c(2, 4, 8), c(3, 5, 9))
    coordinates <- data.frame(x = c(2, 1), y = 1)
    shared <- make_msi_experiment(masses, signal, coordinates)
    arrays <- make_msi_arrays(rep(list(masses), 2),
        lapply(1:2, function(i) signal[, i]), coordinates)
    model <- fwhm(function(mz) rep(0.1, length(mz)))
    for (x in list(shared, arrays)) {
        Cardinal::pixelData(x)$region <- c("B", "A")
        before <- list(mz = Cardinal::mz(x), intensity = Cardinal::intensity(x))
        result <- binByFwhm(x, model, binUnits = "mz")
        expect_s4_class(result, "MSImagingExperiment")
        expect_s4_class(Cardinal::intensity(result), "matter")
        expect_equal(Cardinal::mz(result), c(100, 100.05, 100.1))
        expect_equal(as.matrix(Cardinal::intensity(result)),
            rbind(c(6, 8), c(0, 0), c(8, 9)), ignore_attr = TRUE)
        expect_identical(Cardinal::pixelData(result), Cardinal::pixelData(x))
        expect_identical(list(mz = Cardinal::mz(x), intensity = Cardinal::intensity(x)), before)
        info <- S4Vectors::metadata(result)$moleculaRBinning
        expect_equal(info$resolution, 0.05)
        expect_equal(info$massRange, range(masses))
        expect_equal(info$gridRange, c(100, 100.1))
        quarter <- binByFwhm(x, model, binsPerFwhm = 4, binUnits = "mz")
        expect_equal(S4Vectors::metadata(quarter)$moleculaRBinning$resolution, 0.025)
        expect_equal(as.matrix(Cardinal::intensity(quarter))[1:2, ], signal[1:2, ], ignore_attr = TRUE)
        for (method in c("sum", "mean", "max", "min")) {
            actual <- binByFwhm(x, model, method = method)
            direct <- Cardinal::bin(x, ref = Cardinal::mz(actual), tolerance =
                S4Vectors::metadata(actual)$moleculaRBinning$resolution / 2,
                units = "ppm", method = method, verbose = FALSE)
            expect_equal(as.matrix(Cardinal::intensity(actual)),
                as.matrix(Cardinal::intensity(direct)))
        }
    }
})

test_that("FWHM binning validates models and controls and honors overrides", {
    x <- make_msi_experiment()
    model <- fwhm(function(mz) mz * 20e-6)
    expect_equal(S4Vectors::metadata(binByFwhm(x, model))$moleculaRBinning$resolution, 10)
    expect_error(binByFwhm(x), "fwhmObj")
    expect_error(binByFwhm(list(), model), "Cardinal")
    expect_error(binByFwhm(Cardinal::normalize(x), model), "process")
    expect_error(binByFwhm(x, model, verbose = NA), "verbose")
    for (bad in c(0, -1, NA, Inf)) {
        expect_error(binByFwhm(x, model, binsPerFwhm = bad), "binsPerFwhm")
        expect_error(binByFwhm(x, model, binResolution = bad), "binResolution")
        expect_error(binByFwhm(x, fwhm(function(mz) rep(bad, length(mz)))) , "positive finite FWHM")
    }
    expect_error(binByFwhm(x, model, massRange = c(101, 100)), "massRange")
    override <- binByFwhm(x, fwhm(function(mz) stop("unused")),
        binResolution = 0.5, binUnits = "mz", massRange = c(100, 101))
    expect_equal(Cardinal::mz(override), c(100, 100.5, 101))
    single <- make_msi_arrays(list(100), list(3), data.frame(x = 1, y = 1))
    expect_equal(as.numeric(Cardinal::intensity(binByFwhm(single, model))), 3)
    Cardinal::intensity(x)[1, 1] <- -1
    expect_error(binByFwhm(x, model, validate = TRUE), "finite, non-negative")
})

test_that("FWHM binning retains file backing and leaves imzML sources untouched", {
    x <- make_msi_experiment()
    path <- write_msi_pair(x[, 1:2], tempfile(fileext = ".imzML"))
    files <- c(path, sub("[.]imzML$", ".ibd", path))
    on.exit(unlink(files))
    before <- tools::md5sum(files)
    model <- fwhm(function(mz) rep(0.1, length(mz)))
    for (representation in c("MSImagingArrays", "MSImagingExperiment")) {
        loaded <- readMsi(path, as = representation, verbose = FALSE)
        result <- binByFwhm(loaded, model, binUnits = "mz")
        expect_s4_class(Cardinal::intensity(result), "matter")
        expect_equal(colSums(as.matrix(Cardinal::intensity(result))), c(16, 12))
    }
    expect_identical(tools::md5sum(files), before)
})

test_that("default binning defers intensity access and checks to Cardinal", {
    model <- fwhm(function(mz) rep(0.1, length(mz)))
    for (x in list(make_msi_arrays(), make_msi_experiment())) {
        # Fail on intensity access by the wrapper, while allowing Cardinal to
        # build its view through its own native spectra accessors.
        testthat::local_mocked_bindings(
            intensity = function(...) stop("intensity values requested"),
            .package = "Cardinal")
        expect_no_error(binByFwhm(x, model))
        expect_no_error(binByFwhm(x, model, massRange = c(100, 101)))
        expect_error(binByFwhm(x, model, validate = TRUE), "intensity values requested")
    }
})

test_that("mass access is skipped for an explicit range and shared axes are read once", {
    model <- fwhm(function(mz) rep(0.1, length(mz)))
    originalMz <- Cardinal::mz
    reads <- 0L
    x <- make_msi_experiment()
    testthat::local_mocked_bindings(mz = function(object, ...) {
        if (identical(object, x)) reads <<- reads + 1L
        originalMz(object, ...)
    }, .package = "Cardinal")
    binByFwhm(x, model, massRange = c(100, 101))
    expect_identical(reads, 0L)
    binByFwhm(x, model)
    expect_identical(reads, 1L)
    x <- make_msi_arrays(list(100, 102), list(1, 2), data.frame(x = 1:2, y = 1))
    reads <- 0L
    binByFwhm(x, model, massRange = c(100, 101))
    expect_identical(reads, 0L)
    result <- binByFwhm(x, model)
    expect_equal(S4Vectors::metadata(result)$moleculaRBinning$massRange, c(100, 102))
})

test_that("optional validation adds moleculaR's strict spectral policy", {
    model <- fwhm(function(mz) rep(0.1, length(mz)))
    shared <- make_msi_experiment()
    arrays <- make_msi_arrays()
    for (x in list(shared, arrays)) {
        ordinary <- binByFwhm(x, model)
        validated <- binByFwhm(x, model, validate = TRUE)
        expect_equal(as.matrix(Cardinal::intensity(ordinary)),
            as.matrix(Cardinal::intensity(validated)))
        for (bad in list(NA, 1, logical(), c(TRUE, FALSE))) {
            expect_error(binByFwhm(x, model, validate = bad), "validate")
        }
    }
    Cardinal::intensity(shared)[1, 1] <- -1
    Cardinal::intensity(arrays)[[1]][1] <- -1
    for (x in list(shared, arrays)) {
        result <- binByFwhm(x, model)
        direct <- Cardinal::bin(x, ref = Cardinal::mz(result), tolerance =
            S4Vectors::metadata(result)$moleculaRBinning$resolution / 2,
            units = "ppm", method = "sum", verbose = FALSE)
        expect_equal(as.matrix(Cardinal::intensity(result)),
            as.matrix(Cardinal::intensity(direct)))
        expect_error(binByFwhm(x, model, validate = TRUE), "finite, non-negative")
    }
})
