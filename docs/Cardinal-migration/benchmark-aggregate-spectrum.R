# Small, reproducible file-backed utility check; this is not Phase 7 acceptance.
# Run from the repository root with Rscript --vanilla.
.libPaths(c(file.path(getwd(), "renv/library/cardinal-migration"), .libPaths()))
Sys.setenv(RENV_CONFIG_AUTOLOADER_ENABLED = "FALSE")
pkgload::load_all(".", quiet = TRUE)

benchmark <- function() {
    nFeatures <- 512L
    nPixels <- 4096L
    backing <- tempfile("aggregate-benchmark-", fileext = ".bin")
    trace <- tempfile("aggregate-allocations-", fileext = ".txt")
    on.exit(unlink(c(backing, trace)), add = TRUE)
    signal <- matter::matter_mat(data = NULL, path = backing, type = "double",
        nrow = nFeatures, ncol = nPixels, readonly = FALSE)
    # Generate only one source block at a time; every seventh pixel has zero signal.
    for (start in seq.int(1L, nFeatures, by = 64L)) {
        rows <- seq.int(start, min(nFeatures, start + 63L))
        values <- outer(rows, seq_len(nPixels), function(feature, pixel) feature + pixel / 10000)
        values[, seq_len(nPixels) %% 7L == 0L] <- 0
        signal[rows, ] <- values
    }
    positions <- data.frame(x = rep(1:64, times = 64), y = rep(1:64, each = 64))
    x <- Cardinal::MSImagingExperiment(
        spectraData = list(intensity = signal),
        featureData = Cardinal::MassDataFrame(100 + seq_len(nFeatures) / 10),
        pixelData = Cardinal::PositionDataFrame(positions), centroided = TRUE)
    Cardinal::pixelData(x)$region <- ifelse(positions$x <= 32 & positions$y <= 32, "ROI", "other")
    pixels <- which(Cardinal::pixelData(x)$region == "ROI")
    original <- tools::md5sum(backing)
    reports <- list()
    for (method in c("mean", "sum", "max")) {
        # An independent per-feature base-R reference never constructs a global matrix.
        expected <- vapply(seq_len(nFeatures), function(feature) {
            values <- feature + pixels / 10000
            values[pixels %% 7L == 0L] <- 0
            switch(method, mean = mean(values), sum = sum(values), max = max(values))
        }, numeric(1))
        profiling <- isTRUE(capabilities("profmem"))
        if (profiling) Rprofmem(trace)
        timing <- system.time(result <- aggregateSpectrum(x,
            subset = region == "ROI", method = method, featureChunkSize = 64))
        if (profiling) Rprofmem(NULL)
        allocations <- if (profiling) {
            lines <- readLines(trace, warn = FALSE)
            as.numeric(sub(" .*", "", lines[grepl("^[0-9]+ ", lines)]))
        } else numeric()
        stopifnot(isTRUE(all.equal(result$intensity, expected, tolerance = 1e-12)),
            identical(tools::md5sum(backing), original),
            methods::is(Cardinal::intensity(x), "matter"))
        reports[[method]] <- data.frame(
            method = method, features = nFeatures, sourcePixels = nPixels,
            selectedPixels = length(pixels), featureRowsPerBlock = 64L,
            denseBlockPayloadBytes = 8 * 64 * length(pixels),
            elapsedSeconds = unname(timing["elapsed"]),
            maxRecordedAllocationBytes = if (length(allocations)) max(allocations) else NA_real_,
            maxAbsoluteDifference = max(abs(result$intensity - expected)),
            sourceUnchanged = TRUE)
    }
    report <- do.call(rbind, reports)
    utils::write.csv(report, "docs/Cardinal-migration/aggregate-spectrum-benchmark.csv", row.names = FALSE)
    print(report)
    cat("Allocation sizes are individual Rprofmem records, not peak resident memory.\n")
}
benchmark()
