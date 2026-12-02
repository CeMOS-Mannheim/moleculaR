utility_fixture <- function() readRDS(test_path("..", "fixtures", "legacy", "phase6", "utilities.rds"))

test_that("public utilities remain discoverable without legacy spectral dependencies", {
    exports <- getNamespaceExports("moleculaR")
    expect_true(all(c(
        "focusPlot", "superimposeNoise", "shrinkData", ".shrinkData",
        "simulatespp", "normalizeIntensity", "filterPeaks", "createSparseMat",
        "sparseIntensityMatrix", "readCentrData", "recreateExData", "readExampleData",
        "createHotspotWin", "transformIntensity", "initLipidSearch"
    ) %in% exports))
    expect_false(any(c("MALDIquant", "MALDIquantForeign") %in% loadedNamespaces()))
    example <- readExampleData()
    expect_s4_class(example$msData, "MSImagingArrays")
    expect_true(methods::is(Cardinal::intensity(example$msData), "matter"))
    expect_equal(.msiNumberOfPixels(example$msData), 1024)
    expect_s3_class(example$fwhmObj, "fwhm")
    expect_true(example$provenance$reduced)
    expect_equal(example$sldb, loadSwissDB())
    expect_identical(example$databaseInfo, attr(example$sldb, "swisslipids"))
    expect_equal(.msiExtractIon(
        readExampleData(TRUE)$msData, 788.5447,
        getFwhm(example$fwhmObj, 788.5447)
    ), .msiExtractIon(
        example$msData, 788.5447,
        getFwhm(example$fwhmObj, 788.5447)
    ))
    first <- simulatespp(.1, .1, seq_len(10000), 2, backgroundLength = 20, seed = 4, sppPlot = FALSE)
    second <- simulatespp(.1, .1, seq_len(10000), 2, backgroundLength = 20, seed = 4, sppPlot = FALSE)
    expect_equal(first$x, second$x)
    expect_equal(first$y, second$y)
    expect_equal(first$marks$intensity, second$marks$intensity)
})

test_that("focused plots read one spectrum and preserve target-width-color pairing", {
    grDevices::pdf(tempfile(fileext = ".pdf"))
    on.exit(grDevices::dev.off())
    for (x in list(make_msi_arrays(), make_msi_experiment())) {
        result <- focusPlot(x, c(101, 100), c(.2, .1), col = c("blue", "red"), pixel = 2)
        expect_equal(result$targets$m, c(100, 101))
        expect_equal(result$targets$fwhm, c(.1, .2))
        expect_equal(result$targets$col, c("red", "blue"))
        expect_equal(sum(result$intensity), 12)
        expect_error(focusPlot(x, 100, .1, pixel = 0), "pixel")
        expect_error(focusPlot(Cardinal::normalize(x), 100, .1), "process")
    }
    profile <- list(mz = c(99.9, 100, 100.1), intensity = c(1, 2, 1))
    expect_equal(focusPlot(profile, 100, .1)$intensity, profile$intensity)
    expect_warning(focusPlot(profile, 200, .1), "No measured")
    expect_no_error(focusPlot(list(mz = 100, intensity = 0), 100, .1))
    for (bad in list(0, NA_real_, Inf)) expect_error(focusPlot(profile, 100, bad), "fwhm")
    expect_error(focusPlot(profile, 100, .1, col = c("red", "blue")), "col")
    expect_error(focusPlot(profile, 100, .1, sigmalim = 0), "sigmalim")
})

test_that("Gaussian SVG export uses a public standard device and restores the caller device", {
    grDevices::pdf(tempfile(fileext = ".pdf"))
    on.exit(grDevices::dev.off())
    device <- grDevices::dev.cur()
    path <- tempfile(fileext = ".svg")
    result <- gaussWeight(c(99.9, 100, 100.1), 100, .1, savePlot = TRUE, path = path)
    expect_equal(result, c(1 / 16, 1, 1 / 16), tolerance = 1e-12)
    expect_identical(grDevices::dev.cur(), device)
    expect_gt(file.size(path), 100)
})

test_that("sparse export retains feature orientation, duplicates, zeros and metadata", {
    x <- make_msi_experiment()
    result <- createSparseMat(x, featureChunkSize = 1)
    expect_equal(as.matrix(result$spmat), t(as.matrix(Cardinal::intensity(x))))
    expect_equal(result$coordinates, .msiCoordinates(x))
    expect_equal(result$mzAxis, Cardinal::mz(x))
    duplicate <- make_msi_experiment(c(100, 100), rbind(1:3, 4:6))
    expect_equal(as.matrix(createSparseMat(duplicate)$spmat), t(Cardinal::intensity(duplicate)))
    expect_equal(dim(createSparseMat(x[integer(), , drop = FALSE])$spmat), c(3L, 0L))
    expect_error(createSparseMat(make_msi_arrays()), "aligned")
    expect_error(createSparseMat(Cardinal::normalize(x)), "process")
})

test_that("mass selection streams strict intervals and retains empty acquired pixels", {
    width <- 2 * sqrt(2 * log(2))
    x <- make_msi_arrays(
        list(c(103, 100, 97, 96, 100), numeric()),
        list(c(2, 3, 4, 50, 5), numeric()), data.frame(x = 1:2, y = 1)
    )
    S4Vectors::metadata(x)$test <- "retained"
    model <- fwhm(function(m) rep(width, length(m)))
    selected <- shrinkData(x, 100, model)
    expect_equal(Cardinal::mz(selected)[[1]], c(103, 100, 97, 100))
    expect_equal(Cardinal::intensity(selected)[[1]], c(2, 3, 4, 5))
    expect_length(Cardinal::mz(selected)[[2]], 0)
    expect_equal(.msiCoordinates(selected), .msiCoordinates(x))
    expect_equal(.msiRun(selected), .msiRun(x))
    expect_equal(S4Vectors::metadata(selected)$test, "retained")
    expect_true(methods::is(Cardinal::mz(selected), "matter"))
    expect_true(methods::is(Cardinal::intensity(selected), "matter"))
    expect_equal(.msiExtractIon(selected, 100, width, "sum"), c(14, 0))
    expect_equal(.msiExtractIon(.shrinkData(x, 100, model), 100, width, "sum"), c(14, 0))
    empty <- shrinkData(x, numeric(), model)
    expect_equal(.msiExtractIon(empty, 100, width), c(0, 0))
    aligned <- make_msi_experiment()
    Cardinal::featureData(aligned)$label <- letters[1:4]
    expect_equal(S4Vectors::metadata(shrinkData(aligned, 100, model))$moleculaRSourceFeatures$label, letters[1:4])
    path <- write_msi_pair(x, tempfile(fileext = ".imzML"))
    backed <- readMsi(path, verbose = FALSE)
    checksum <- tools::md5sum(.msiBackingState(backed)$path)
    output <- tempfile()
    actual <- shrinkData(backed, 100, model, outfile = output)
    expect_identical(tools::md5sum(.msiBackingState(backed)$path), checksum)
    expect_error(shrinkData(backed, 100, model, outfile = output), "already exists")
    expect_error(shrinkData(make_msi_arrays(centroided = FALSE), 100, model), "centroided")
})

test_that("all noise methods reproduce saved aligned legacy references and retain native metadata", {
    f <- utility_fixture()
    signal <- rbind(c(2, 4, 6), c(10, 20, 30))
    for (arrays in c(TRUE, FALSE)) {
        x <- if (arrays) {
            make_msi_arrays(rep(list(c(100, 200)), 3), lapply(1:3, function(i) signal[, i]), data.frame(x = 1:3, y = 1))
        } else {
            make_msi_experiment(c(100, 200), signal, data.frame(x = 1:3, y = 1))
        }
        for (method in names(f$noise)) {
            actual <- superimposeNoise(x, method = method, mz = 100, fwhm = .1, numSpikedPeaks = 2, seed = 4)
            expect_s4_class(actual, "MSImagingArrays")
            expect_equal(.msiCoordinates(actual), .msiCoordinates(x))
            expect_equal(.msiRun(actual), .msiRun(x))
            expect_equal(Cardinal::experimentData(actual), Cardinal::experimentData(x))
            for (i in 1:3) {
                expect_equal(Cardinal::mz(actual)[[i]], f$noise[[method]]$mz)
                expect_equal(Cardinal::intensity(actual)[[i]], unname(f$noise[[method]]$intensity[, i]), tolerance = 1e-12)
            }
        }
    }
    aligned <- make_msi_experiment(c(100, 200), signal, data.frame(x = 1:3, y = 1))
    actual <- superimposeNoise(spData = aligned, method = "Gaussian", mz = 100, fwhm = .1, seed = 4, returnMat = TRUE)
    expect_equal(t(as.matrix(actual$spmat)), f$noise$Gaussian$intensity, ignore_attr = TRUE)
    expect_error(superimposeNoise(aligned, method = "interference", mz = 100, fwhm = .1, returnMat = TRUE), "returnMat")
    expect_error(superimposeNoise(aligned, method = "Gaussian", mz = 300, fwhm = .1), "No positive")
    expect_error(superimposeNoise(aligned, method = "Gaussian", mz = 100, fwhm = .1, seed = NA), "seed")
    expect_error(superimposeNoise(aligned, spData = aligned, method = "Gaussian", mz = 100, fwhm = .1), "exactly one")
    singleton <- make_msi_arrays(list(100), list(5), data.frame(x = 1, y = 1))
    expect_equal(Cardinal::intensity(superimposeNoise(singleton, method = "Gaussian", mz = 100, fwhm = .1))[[1]], 10)
})

test_that("unaligned noise inserts theoretical peaks and derived files never overwrite inputs", {
    x <- make_msi_arrays()
    before <- Cardinal::intensity(x)[[1]]
    actual <- superimposeNoise(x, method = "Gaussian", mz = 100.001, fwhm = .1, seed = 7)
    expect_equal(sum(Cardinal::mz(actual)[[1]] == 100.001), 1)
    expect_equal(Cardinal::intensity(x)[[1]], before)
    expect_equal(.msiNumberOfPixels(actual), 3)
    expect_gt(Cardinal::intensity(actual)[[3]], 0)
    outfile <- tempfile()
    superimposeNoise(x, method = "Gaussian", mz = 100, fwhm = .1, outfile = outfile, seed = 4)
    expect_error(superimposeNoise(x, method = "Gaussian", mz = 100, fwhm = .1, outfile = outfile), "already exists")
    expect_error(superimposeNoise(x, method = "intensityArtifacts", mz = 100, fwhm = .1, numSpikedPeaks = 4), "numSpikedPeaks")
    expect_error(superimposeNoise(x, method = "Gaussian", mz = 100, fwhm = .1, noiseFactor = -1), "noiseFactor")
})

test_that("an interrupted derived writer removes only its newly owned files", {
    x <- make_msi_arrays()
    prefix <- tempfile()
    calls <- 0L
    transform <- function(spectrum, pixel) {
        calls <<- calls + 1L
        if (calls > 3L) spectrum$intensity[] <- NA_real_
        spectrum
    }
    expect_error(.msiRewriteSpectra(x, transform, prefix, "test", list()), "intensities")
    expect_false(any(file.exists(paste0(prefix, c(".mz.bin", ".intensity.bin")))))
    expect_equal(Cardinal::intensity(x)[[1]], c(2, 10, 4))
})

test_that("example regeneration exports a portable native pair and refuses existing files", {
    x <- fixture_cardinal()
    path <- write_msi_pair(x, tempfile(fileext = ".imzML"))
    annotation <- tempfile(fileext = ".csv")
    writeLines(c("mz", "100"), annotation)
    directory <- tempfile("example-export-")
    dir.create(directory)
    files <- recreateExData(path, pathToMtspc = annotation, saveTo = directory)
    exported <- readMsi(files$imzML, verbose = FALSE)
    meta <- readRDS(files$metadata)
    expect_true(methods::is(Cardinal::intensity(exported), "matter"))
    expect_equal(.msiCoordinates(exported), .msiCoordinates(x))
    width <- getFwhm(meta$fwhmObj, 100)
    expect_equal(.msiExtractIon(exported, 100, width), .msiExtractIon(x, 100, width))
    expect_s3_class(meta$fwhmObj, "fwhm")
    expect_true(meta$provenance$shrunk)
    expect_equal(meta$sldb, loadSwissDB())
    expect_false(any(grepl(tempdir(), capture.output(str(meta)), fixed = TRUE)))
    expect_error(recreateExData(path, saveTo = directory), "already exists")
    expect_equal(.msiExtractIon(readCentrData(path), 100, .1), .msiExtractIon(x, 100, .1))
})
