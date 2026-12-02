# Reproduce Phase 6 controlled numeric comparisons without legacy packages.
# Rscript --vanilla docs/Cardinal-migration/validate-phase6-utilities.R
.libPaths(c(file.path(getwd(), "renv/library/cardinal-migration"), .libPaths()))
pkgload::load_all(".", quiet = TRUE)
stopifnot(!any(c("MALDIquant", "MALDIquantForeign") %in% loadedNamespaces()))
reference <- readRDS("tests/fixtures/legacy/phase6/utilities.rds")
signal <- rbind(c(2, 4, 6), c(10, 20, 30))
reports <- list()
for (arrays in c(TRUE, FALSE)) {
    pixels <- Cardinal::PositionDataFrame(data.frame(x = 1:3, y = 1))
    x <- if (arrays) Cardinal::MSImagingArrays(
        spectraData = list(mz = rep(list(c(100, 200)), 3),
                           intensity = lapply(1:3, function(i) signal[, i])),
        pixelData = pixels, centroided = TRUE, continuous = FALSE) else
        Cardinal::MSImagingExperiment(spectraData = list(intensity = signal),
            featureData = Cardinal::MassDataFrame(c(100, 200)),
            pixelData = pixels, centroided = TRUE)
    for (method in names(reference$noise)) {
        actual <- superimposeNoise(x, method = method, mz = 100, fwhm = .1,
                                    numSpikedPeaks = 2, seed = 4)
        values <- vapply(1:3, function(i) Cardinal::intensity(actual)[[i]],
                          numeric(nrow(reference$noise[[method]]$intensity)))
        difference <- max(abs(values - reference$noise[[method]]$intensity))
        stopifnot(difference == 0)
        reports[[length(reports) + 1L]] <- data.frame(functionName = "superimposeNoise",
            input = if (arrays) "arrays" else "shared", method = method,
            sourceCommit = reference$sourceCommit, maxAbsoluteDifference = difference,
            fileBacked = methods::is(Cardinal::intensity(actual), "matter"))
    }
}
for (custom in c(FALSE, TRUE)) {
    model <- useDefaultFwhm(if (custom) c(massRes = 150000, mass = 400) else NULL)
    difference <- max(abs(getFwhm(model, reference$grid) -
                          if (custom) reference$custom else reference$default))
    stopifnot(difference == 0)
    reports[[length(reports) + 1L]] <- data.frame(functionName = "useDefaultFwhm",
        input = "2001-point grid", method = if (custom) "custom FTICR" else "default FTICR",
        sourceCommit = reference$sourceCommit, maxAbsoluteDifference = difference,
        fileBacked = NA)
}
report <- do.call(rbind, reports)
print(report)
utils::write.csv(report, "docs/Cardinal-migration/phase6-utility-comparison.csv", row.names = FALSE)
