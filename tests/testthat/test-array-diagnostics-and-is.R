# Non-unified axes and unequal intensities expose first-axis assumptions,
# averaging of observations instead of pixels, and failure to sum within bins.
diagnostic_arrays <- function() {
    make_msi_arrays(
        list(c(100, 100.1, 101), c(100.05, 102), numeric()),
        list(c(2, 4, 8), c(6, 12), numeric()),
        data.frame(x = c(3, 1, 2), y = c(1, 2, 1))
    )
}

test_that("array diagnostic statistics sum within bins and include every selected pixel", {
    x <- diagnostic_arrays()
    original <- list(mz = Cardinal::mz(x), intensity = Cardinal::intensity(x))
    # Absolute half-Da bins: the first two masses share a bin, and absent
    # observations, including the empty third pixel, contribute zero.
    expected <- cbind(c(6, 0, 8, 0, 0), c(6, 0, 0, 0, 12), rep(0, 5))
    for (method in c("mean", "sum", "max")) {
        result <- aggregateSpectrum(x, method = method, binResolution = 0.5,
                                    binUnits = "mz", featureChunkSize = 1)
        expect_equal(result$mz, seq(100, 102, by = 0.5))
        expect_equal(result$intensity, switch(method, mean = rowMeans(expected),
            sum = rowSums(expected), max = apply(expected, 1, max)))
        expect_identical(result$metadata$pixels, 1:3)
        expect_identical(result$metadata$binning$withinSpectrum, "sum")
    }
    selected <- aggregateSpectrum(x, subset = x == 1, binResolution = 0.5, binUnits = "mz")
    expect_identical(selected$metadata$pixels, 2L)
    expect_equal(selected$metadata$binning$massRange, c(100.05, 102))
    expect_equal(sum(selected$intensity), 18)
    expect_equal(selected$metadata$binning$gridRange, c(100.05, 102.05))
    expect_identical(list(mz = Cardinal::mz(x), intensity = Cardinal::intensity(x)), original)
})

test_that("array bin resolution follows the estimated FWHM model and explicit overrides", {
    x <- diagnostic_arrays()
    model <- fwhm(function(mz) mz * 20e-6)
    result <- aggregateSpectrum(x, fwhmObj = model)
    expect_equal(result$metadata$binning$resolution, 10)
    expect_identical(result$metadata$binning$binsPerFwhm, 2)
    expect_identical(result$metadata$binning$units, "ppm")
    expect_equal(result$metadata$binning$massRange, c(100, 102))
    # Check the measured spacing, then compare native sums at explicit centres.
    # Regenerating a grid from its last floating-point centre can drop that centre.
    spacingPpm <- 2 * diff(result$mz) / (head(result$mz, -1) + tail(result$mz, -1)) * 1e6
    expect_equal(spacingPpm, rep(10, length(spacingPpm)), tolerance = 1e-7)
    direct <- Cardinal::bin(x, ref = result$mz, tolerance = 5, units = "ppm",
                           method = "sum", verbose = FALSE)
    expect_equal(result$intensity, rowMeans(as.matrix(Cardinal::intensity(direct))))
    quarter <- aggregateSpectrum(x, fwhmObj = model, binsPerFwhm = 4)
    expect_equal(quarter$metadata$binning$resolution, 5)
    absolute <- aggregateSpectrum(x, fwhmObj = model, binUnits = "mz")
    expect_equal(absolute$metadata$binning$resolution, 0.001)
    # A model knot between the regular probe masses must still be inspected.
    narrow <- fwhm(function(mz) ifelse(mz == 100.123456, 0.04, 0.4))
    narrow$peaks <- 100.123456
    expect_equal(aggregateSpectrum(x, fwhmObj = narrow, binUnits = "mz")$metadata$binning$resolution, 0.02)
    override <- aggregateSpectrum(x, fwhmObj = fwhm(function(mz) stop("not needed")),
        binResolution = 0.5, binUnits = "mz", massRange = c(100, 101))
    expect_equal(override$mz, seq(100, 101, 0.5))
    expect_identical(override$metadata$binning$source, "explicit binResolution")
    shared <- make_msi_experiment()
    expect_null(aggregateSpectrum(shared, fwhmObj = model)$metadata$binning)
    expect_equal(aggregateSpectrum(shared, fwhmObj = model)$mz, Cardinal::mz(shared))

    # A 0.1-Da FWHM gives 0.05-Da default spacing. Observations 0.02 Da apart
    # then share a bin, whereas explicit quarter-FWHM spacing separates them.
    close <- make_msi_arrays(list(100, 100.02), list(10, 20), data.frame(x = 1:2, y = 1))
    constant <- fwhm(function(mz) rep(0.1, length(mz)))
    half <- aggregateSpectrum(close, fwhmObj = constant, binUnits = "mz")
    fine <- aggregateSpectrum(close, fwhmObj = constant, binUnits = "mz", binsPerFwhm = 4)
    expect_equal(half$mz, c(100, 100.05))
    expect_equal(half$intensity, c(15, 0))
    expect_equal(fine$mz, c(100, 100.025))
    expect_equal(fine$intensity, c(5, 10))
})

test_that("array diagnostics validate selected observations and binning controls", {
    x <- diagnostic_arrays()
    for (bad in c(NA_real_, Inf, -1, 0)) {
        expect_error(aggregateSpectrum(x, binResolution = bad), "binResolution")
        expect_error(aggregateSpectrum(x, binResolution = 1, binsPerFwhm = bad), "binsPerFwhm")
        expect_error(aggregateSpectrum(x, fwhmObj = fwhm(function(mz) rep(bad, length(mz)))) , "positive finite FWHM")
    }
    for (bad in list(c(102, 100), c(0, 100), c(100, Inf), 100)) {
        expect_error(aggregateSpectrum(x, binResolution = 1, massRange = bad), "massRange")
    }
    empty <- make_msi_arrays(list(numeric()), list(numeric()), data.frame(x = 1, y = 1))
    expect_error(aggregateSpectrum(empty, binResolution = 1), "observed mass")
    single <- make_msi_arrays(list(100), list(3), data.frame(x = 1, y = 1))
    expect_equal(sum(aggregateSpectrum(single, binResolution = 0.1, binUnits = "mz")$intensity), 3)
    for (bad in c(-1, NA_real_, Inf)) {
        invalid <- diagnostic_arrays()
        Cardinal::intensity(invalid)[[1]][1] <- bad
        expect_error(aggregateSpectrum(invalid, binResolution = 1), "finite, non-negative")
        expect_no_error(aggregateSpectrum(invalid, binResolution = 1, subset = x == 1))
    }
})

test_that("file-backed array diagnostics and focused views retain original axes and metadata", {
    x <- diagnostic_arrays()
    # imzML does not require serialization of an empty spectrum for this check.
    path <- write_msi_pair(x[1:2], tempfile(fileext = ".imzML"))
    files <- c(path, sub("[.]imzML$", ".ibd", path))
    on.exit(unlink(files))
    checksums <- tools::md5sum(files)
    backed <- readMsi(path, verbose = FALSE)
    before <- list(mz = Cardinal::mz(backed), intensity = Cardinal::intensity(backed))
    model <- fwhm(function(mz) rep(0.1, length(mz)))
    expect_equal(aggregateSpectrum(backed, fwhmObj = model)$intensity,
                 aggregateSpectrum(x[1:2], fwhmObj = model)$intensity)
    grDevices::pdf(tempfile(fileext = ".pdf"))
    on.exit(grDevices::dev.off(), add = TRUE)
    plotted <- focusPlot(backed, 100.05, fwhmObj = model, method = "mean")
    sigma <- 0.1 / (2 * sqrt(2 * log(2)))
    expect_equal(plotted$metadata$binning$massRange, 100.05 + c(-6, 6) * sigma)
    expect_equal(plotted$targets$fwhm, 0.1)
    expect_identical(plotted$metadata$binning$binsPerFwhm, 2)
    expect_equal(plotted$metadata$binning$resolution,
        (0.1 / max(plotted$metadata$binning$massRange) * 1e6) / 2)
    expect_identical(plotted$metadata$pixels, 1:2)
    numericWidths <- focusPlot(backed, 100.05, 0.1, method = "mean")
    expect_equal(numericWidths$intensity, plotted$intensity)
    expect_null(focusPlot(backed, 100.05, fwhmObj = model)$metadata)
    expect_identical(list(mz = Cardinal::mz(backed), intensity = Cardinal::intensity(backed)), before)
    expect_identical(tools::md5sum(files), checksums)
})

test_that("IS missing and zero factors borrow spatially nearest original donors within each run", {
    coordinates <- data.frame(x = c(10, 0, 9, 1, 5, 0, 1), y = 0)
    runs <- c(rep("A", 5), "B", "B")
    # Pixel 3 is near donor 1 despite donor 2 being nearer in acquisition order.
    # Pixel 5 is tied and must use original donor 1, never imputed pixel 3/4.
    intensity <- list(c(2, 20), c(10, 30), 18, c(0, 40), 50, c(100, 60), 70)
    masses <- lapply(intensity, function(z) if (length(z) == 2) c(100, 200) else 200)
    x <- make_msi_arrays(masses, intensity, coordinates, runs)
    original <- list(mz = Cardinal::mz(x), intensity = Cardinal::intensity(x))
    result <- normalizeIntensity(x, "IS", mz = 100, tol = 0, scale = 2)
    donors <- c(1L, 2L, 1L, 2L, 1L, 6L, 6L)
    divisors <- c(1, 5, 1, 5, 1, 50, 50)
    expect_equal(lapply(seq_along(intensity), function(i) as.numeric(Cardinal::intensity(result)[[i]])),
                 Map(`/`, intensity, divisors))
    expect_equal(Cardinal::pixelData(result)$moleculaRNormalizationFactor, divisors)
    expect_equal(Cardinal::pixelData(result)$moleculaRISRawFactor, c(1, 5, NA, 0, NA, 50, NA))
    expect_identical(Cardinal::pixelData(result)$moleculaRISSourcePixel, donors)
    expect_identical(Cardinal::pixelData(result)$moleculaRISFactorImputed, c(FALSE, FALSE, TRUE, TRUE, TRUE, FALSE, TRUE))
    expect_true(methods::is(Cardinal::intensity(result), "matter"))
    expect_identical(list(mz = Cardinal::mz(x), intensity = Cardinal::intensity(x)), original)
    expect_output(normalizeIntensity(x, "IS", mz = 100, tol = 0, verbose = TRUE), "borrowed 4")
    # Equal spatial coordinates in two runs must not allow cross-run donation.
    outfile <- tempfile(fileext = ".bin")
    missingRun <- make_msi_arrays(list(c(100, 200), 200), list(c(2, 5), 10),
        data.frame(x = c(1, 1), y = 1), runs = c("A", "B"))
    expect_error(normalizeIntensity(missingRun, "IS", mz = 100, tol = 0, outfile = outfile), "run 'B'")
    expect_false(file.exists(outfile))
})

test_that("nearest IS donor search agrees with a dense distance oracle and resolves large ties", {
    set.seed(239)
    coordinates <- data.frame(x = sample(1:100, 40), y = sample(1:100, 40))
    donors <- c(3L, 7L, 12L, 17L, 23L, 32L, 40L)
    targets <- setdiff(1:40, donors)
    expected <- vapply(targets, function(i) {
        distance <- (coordinates$x[donors] - coordinates$x[i])^2 +
            (coordinates$y[donors] - coordinates$y[i])^2
        min(donors[distance == min(distance)])
    }, integer(1))
    expect_identical(.msiNearestISDonors(coordinates, targets, donors), expected)
    coordinates <- data.frame(x = c(1, -1, 0, 0, 0), y = c(0, 0, 1, -1, 0))
    expect_identical(.msiNearestISDonors(coordinates, 5L, 1:4), 1L)
})

test_that("shared-axis and file-backed IS replacement preserve signals and source files", {
    signal <- rbind(c(2, 0, 10), c(20, 40, 30))
    x <- make_msi_experiment(c(100, 200), signal,
                             data.frame(x = c(10, 9, 0), y = 1))
    normalized <- normalizeIntensity(x, "IS", mz = 100, tol = 0)
    expect_equal(as.matrix(Cardinal::intensity(normalized)), sweep(signal, 2, c(2, 2, 10), "/"), ignore_attr = TRUE)
    expect_equal(.msiExtractIon(normalized, 200, 0.1), c(10, 20, 3), ignore_attr = TRUE)
    path <- write_msi_pair(x, tempfile(fileext = ".imzML"))
    files <- c(path, sub("[.]imzML$", ".ibd", path))
    on.exit(unlink(files))
    before <- tools::md5sum(files)
    backed <- readMsi(path, as = "MSImagingExperiment", verbose = FALSE)
    expect_equal(as.matrix(Cardinal::intensity(normalizeIntensity(backed, "IS", mz = 100, tol = 0))),
                 as.matrix(Cardinal::intensity(normalized)), ignore_attr = TRUE)
    expect_identical(tools::md5sum(files), before)
    empty <- make_msi_arrays(list(100, numeric()), list(0, numeric()), data.frame(x = 1:2, y = 1))
    unchanged <- normalizeIntensity(empty, "IS", mz = 100, tol = 0)
    expect_equal(Cardinal::pixelData(unchanged)$moleculaRNormalizationFactor, c(1, 1))
    expect_true(all(is.na(Cardinal::pixelData(unchanged)$moleculaRISSourcePixel)))
    expect_false(any(Cardinal::pixelData(unchanged)$moleculaRISFactorImputed))
})
