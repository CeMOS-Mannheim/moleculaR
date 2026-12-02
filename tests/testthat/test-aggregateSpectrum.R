# Asymmetric acquisition order, an all-zero feature, and mixed ROI tags expose
# transposes, dropped zero pixels and unintended reordering in spectral summaries.
roi_experiment <- function() {
    x <- make_msi_experiment(
        mz = c(100, 100.1, 101, 102),
        intensity = rbind(
            c(0, 2, 4, 8, 0, 6), c(12, 10, 8, 6, 4, 2),
            rep(0, 6), c(1, 0, 3, 0, 5, 0)
        ),
        coordinates = data.frame(x = c(3, 1, 2, 1, 2, 3), y = c(2, 1, 1, 2, 2, 1))
    )
    Cardinal::pixelData(x)$region <- factor(c("tumour", "tumour", "control", "control", "tumour", "control"))
    x
}

test_that("shared-axis summaries match independent dense calculations and preserve input", {
    x <- roi_experiment()
    signal <- as.matrix(Cardinal::intensity(x))
    pixels <- Cardinal::pixelData(x)
    processing <- ProtGenerics::processingData(x)
    set.seed(19)
    seed <- .Random.seed
    expected <- list(mean = rowMeans(signal), sum = rowSums(signal), max = apply(signal, 1, max))
    for (method in names(expected)) {
        for (size in c(1, 3, 20)) {
            result <- aggregateSpectrum(x, method = method, featureChunkSize = size)
            expect_identical(result$mz, as.numeric(Cardinal::mz(x)))
            expect_equal(result$intensity, unname(expected[[method]]), tolerance = 1e-12)
            expect_identical(result$metadata$method, method)
            expect_identical(result$metadata$nPixels, 6L)
            expect_identical(result$metadata$pixels, 1:6)
            expect_identical(result$metadata$centroided, TRUE)
            expect_equal(result$intensity[3], 0)
        }
    }
    expect_identical(.Random.seed, seed)
    expect_identical(Cardinal::intensity(x), signal)
    expect_identical(Cardinal::pixelData(x), pixels)
    expect_identical(ProtGenerics::processingData(x), processing)
    expect_output(aggregateSpectrum(x, verbose = TRUE), "100%")
})

test_that("ROI windows, exact coordinates and metadata expressions intersect in acquisition order", {
    x <- roi_experiment()
    signal <- as.matrix(Cardinal::intensity(x))
    window <- spatstat.geom::owin(c(0.5, 2.5), c(0.5, 2.5))
    result <- aggregateSpectrum(x, roi = window)
    expect_identical(result$metadata$pixels, 2:5)
    expect_equal(result$intensity, rowMeans(signal[, 2:5]))
    hole <- spatstat.geom::disc(radius = 0.2, centre = c(2, 1))
    result <- aggregateSpectrum(x, roi = spatstat.geom::setminus.owin(window, hole))
    expect_identical(result$metadata$pixels, c(2L, 4L, 5L))

    coordinates <- data.frame(x = c(2, 1), y = c(2, 1))
    wanted <- "tumour"
    result <- aggregateSpectrum(x,
        roi = window, coordinates = coordinates,
        subset = region == wanted, method = "sum"
    )
    expect_identical(result$metadata$pixels, c(2L, 5L))
    expect_equal(result$intensity, rowSums(signal[, c(2, 5)]))
    expect_equal(result$metadata$selection$coordinates, coordinates)
    expect_equal(result$metadata$selection$roi, window)
    expect_identical(result$metadata$selection$subset, "region == wanted")
    expect_identical(result$metadata$nPixels, 2L)

    # Metadata names take precedence over a same-named variable in the caller.
    region <- "absent"
    expect_identical(aggregateSpectrum(x, subset = region == "tumour")$metadata$pixels, c(1L, 2L, 5L))
    expect_identical(aggregateSpectrum(x, subset = x <= 2 & y == 1)$metadata$pixels, c(2L, 3L))
    selected <- c(TRUE, FALSE, TRUE, FALSE, FALSE, FALSE)
    expect_identical(aggregateSpectrum(x, subset = selected)$metadata$pixels, c(1L, 3L))
    expect_identical(aggregateSpectrum(x, subset = TRUE)$metadata$pixels, 1:6)

    # A disconnected union selects only the two matching acquired centres.
    disjoint <- spatstat.geom::union.owin(
        spatstat.geom::owin(c(2.5, 3.5), c(1.5, 2.5)),
        spatstat.geom::owin(c(0.5, 1.5), c(0.5, 1.5))
    )
    expect_identical(aggregateSpectrum(x, roi = disjoint)$metadata$pixels, c(1L, 2L))
    for (table in list(as.matrix(coordinates), S4Vectors::DataFrame(coordinates))) {
        expect_identical(aggregateSpectrum(x, coordinates = table)$metadata$pixels, c(2L, 5L))
    }
})

test_that("coordinate matching is exact and shared features are never merged or reordered", {
    x <- make_msi_experiment(
        mz = c(100, 100, 101), intensity = rbind(1:3, 4:6, 7:9),
        coordinates = data.frame(x = c(1, 1 + 2^-50, 2), y = 1)
    )
    result <- aggregateSpectrum(x, coordinates = data.frame(x = 1 + 2^-50, y = 1))
    expect_identical(result$metadata$pixels, 2L)
    expect_equal(result$mz, c(100, 100, 101))
    expect_equal(result$intensity, c(2, 5, 8))
    expect_error(aggregateSpectrum(x, coordinates = data.frame(x = 1 + 2^-49, y = 1)), "exact acquired")
})

test_that("aggregation supports profiles and requires one selected run", {
    x <- roi_experiment()
    for (status in list(FALSE, NA)) {
        ProtGenerics::centroided(x) <- status
        result <- aggregateSpectrum(x)
        expect_identical(result$metadata$centroided, status)
        expect_equal(result$intensity, rowMeans(Cardinal::intensity(x)))
    }
    Cardinal::run(x) <- factor(c("A", "A", "B", "B", "A", "B"))
    expect_error(aggregateSpectrum(x), "single run")
    result <- aggregateSpectrum(x, subset = run == "A")
    expect_identical(result$metadata$run, "A")
    expect_identical(result$metadata$pixels, c(1L, 2L, 5L))
})

test_that("invalid selections and unaligned inputs fail with actionable errors", {
    x <- roi_experiment()
    expect_error(aggregateSpectrum(make_msi_arrays()), "Bin/align.*Cardinal.*MSImagingExperiment")
    expect_error(aggregateSpectrum(list()), "MSImagingExperiment")
    expect_error(aggregateSpectrum(Cardinal::normalize(x)), "process")
    expect_error(aggregateSpectrum(x[integer(), , drop = FALSE]), "shared mass feature")
    expect_error(aggregateSpectrum(x, method = "median"), "arg")
    expect_error(aggregateSpectrum(x, roi = c(1, 2)), "owin")
    expect_error(aggregateSpectrum(x, roi = spatstat.geom::owin(c(10, 11), c(10, 11))), "No acquired pixels")
    expect_error(aggregateSpectrum(x, subset = FALSE), "No acquired pixels")
    for (bad in list(NA, c(TRUE, FALSE), 1:6, logical())) {
        expect_error(aggregateSpectrum(x, subset = bad), "subset must")
    }
    for (bad in list(
        data.frame(x = 1), data.frame(x = numeric(), y = numeric()),
        data.frame(x = NA_real_, y = 1), data.frame(x = "1", y = 1)
    )) {
        expect_error(aggregateSpectrum(x, coordinates = bad), "coordinates")
    }
    expect_error(aggregateSpectrum(x, coordinates = data.frame(x = c(1, 1), y = c(1, 1))), "repeated")
    expect_error(aggregateSpectrum(x, coordinates = data.frame(x = 9, y = 1)), "exact acquired")
    for (bad in list(0, 1.5, NA_real_)) {
        expect_error(aggregateSpectrum(x, featureChunkSize = bad), "featureChunkSize")
    }
    expect_error(aggregateSpectrum(x, verbose = NA), "verbose")
})

test_that("invalid selected signal is detected before aggregation can hide it", {
    for (bad in c(-1, NA_real_, NaN, Inf)) {
        x <- roi_experiment()
        Cardinal::intensity(x)[1, 1] <- bad
        for (method in c("mean", "sum", "max")) {
            expect_error(aggregateSpectrum(x, method = method), "finite, non-negative")
        }
        # Invalid signal outside the selected region is never part of its summary.
        expect_no_error(aggregateSpectrum(x, subset = x == 1))
    }
    x <- make_msi_experiment(mz = 100, intensity = matrix(rep(.Machine$double.xmax, 3), nrow = 1))
    expect_error(aggregateSpectrum(x, method = "sum"), "finite, non-negative")
})

test_that("file-backed summaries match resident data without modifying their source", {
    x <- roi_experiment()
    path <- write_msi_pair(x, tempfile(fileext = ".imzML"))
    files <- c(path, sub("[.]imzML$", ".ibd", path))
    on.exit(unlink(files))
    original <- tools::md5sum(files)
    backed <- readMsi(path, as = "MSImagingExperiment", memory = FALSE, verbose = FALSE)
    expect_true(methods::is(Cardinal::intensity(backed), "matter"))
    before <- Cardinal::pixelData(backed)
    for (method in c("mean", "sum", "max")) {
        result <- aggregateSpectrum(backed, method = method, subset = x <= 2, featureChunkSize = 1)
        expected <- aggregateSpectrum(x, method = method, subset = x <= 2)
        expect_equal(result$mz, expected$mz)
        expect_equal(result$intensity, expected$intensity)
        expect_identical(result$metadata$pixels, expected$metadata$pixels)
    }
    expect_true(methods::is(Cardinal::intensity(backed), "matter"))
    expect_identical(Cardinal::pixelData(backed), before)
    expect_identical(tools::md5sum(files), original)
})

test_that("focused plots delegate aggregation and preserve metadata and display overrides", {
    x <- roi_experiment()
    grDevices::pdf(tempfile(fileext = ".pdf"))
    on.exit(grDevices::dev.off())
    originalPlot <- graphics::plot
    types <- character()
    local_mocked_bindings(plot = function(...) {
        types <<- c(types, list(...)$type)
        originalPlot(...)
    }, .package = "base")

    wanted <- "tumour"
    for (method in c("mean", "sum", "max")) {
        spectrum <- aggregateSpectrum(x, subset = region == wanted, method = method)
        separate <- focusPlot(spectrum, 101, 1)
        direct <- focusPlot(x, 101, 1, subset = region == wanted, method = method, featureChunkSize = 1)
        expect_identical(direct, separate)
        expect_identical(tail(types, 2), c("h", "h"))
    }
    window <- spatstat.geom::owin(c(0.5, 2.5), c(0.5, 2.5))
    expect_equal(focusPlot(x, 101, 1, roi = window)$intensity, aggregateSpectrum(x, roi = window)$intensity)
    coordinates <- data.frame(x = 1, y = 1)
    expect_equal(
        focusPlot(x, 101, 1, coordinates = coordinates)$intensity,
        aggregateSpectrum(x, coordinates = coordinates)$intensity
    )
    expect_identical(focusPlot(x, 101, 1, method = "sum")$metadata$nPixels, 6L)
    expect_error(focusPlot(x, 101, 1, pixel = 2, method = "mean"), "either pixel")
    expect_error(focusPlot(make_msi_arrays(), 101, 1, method = "mean"), "Bin/align")
    expect_error(focusPlot(x, 101, 1, subset = FALSE), "No acquired pixels")
    focusPlot(aggregateSpectrum(x), 101, 1, type = "p")
    expect_identical(tail(types, 1), "p")
    ProtGenerics::centroided(x) <- FALSE
    focusPlot(aggregateSpectrum(x), 101, 1)
    expect_identical(tail(types, 1), "l")
    expect_null(focusPlot(x, 101, 1, pixel = 2)$metadata)
})
