# Development-only measurements. Source files are read-only; large results and
# diagnostic logs belong in ignored renv/local/phase7. No runtime dependencies
# or scientific algorithms are introduced by this harness.

phase7WriteReport <- function(lines, path) {
    lines <- sub("[ \t]+$", "", lines)
    while (length(lines) && !nzchar(tail(lines, 1L))) lines <- head(lines, -1L)
    writeLines(lines, path)
}

phase7Prepare <- function(path, directory) {
    suppressPackageStartupMessages(library(moleculaR))
    x <- readMsi(path, memory = FALSE, verbose = FALSE)
    coordinates <- as.data.frame(Cardinal::coord(x))
    indices <- unique(round(seq(1, nrow(coordinates), length.out = 128)))
    spectra <- lapply(indices, function(i) moleculaR:::.msiSpectrumVectors(x, i))
    candidates <- do.call(rbind, lapply(seq_along(spectra), function(i) {
        s <- spectra[[i]]
        strongest <- head(order(s$intensity, decreasing = TRUE), 50)
        data.frame(mz = s$mz[strongest], intensity = s$intensity[strongest], pixel = indices[i])
    }))
    candidates <- candidates[order(candidates$intensity, decreasing = TRUE), ]
    # Separate technical targets by more than their nominal search intervals.
    keep <- integer()
    for (i in seq_len(nrow(candidates))) {
        if (!length(keep) || all(abs(candidates$mz[keep] - candidates$mz[i]) >
            7 * candidates$mz[i] / 40000)) {
            keep <- c(keep, i)
        }
    }
    candidates <- candidates[keep, ]
    bins <- candidates[!duplicated(floor(candidates$mz / 50)), ]
    bins <- bins[order(bins$mz), ]
    main <- bins[unique(round(seq(1, nrow(bins), length.out = 8))), ]
    panel <- rbind(main, candidates[!candidates$mz %in% main$mz, ])
    panel <- head(panel, 64)
    stopifnot(nrow(main) == 8L, nrow(panel) == 64L)
    panel$target <- seq_len(nrow(panel))
    panel$fwhm <- getFwhm(useDefaultFwhm(modality = "timsTOF"), panel$mz)
    utils::write.csv(panel, "docs/Cardinal-migration/phase7-targets.csv", row.names = FALSE)
    lengths <- lengths(Cardinal::mz(x))
    info <- list(
        dataset = basename(path), pixels = nrow(coordinates), peaks = sum(lengths),
        peaksPerPixel = summary(lengths), emptySpectra = sum(lengths == 0),
        imzmlBytes = file.size(path), ibdBytes = file.size(sub("[.]imzML$", ".ibd", path)),
        centroided = ProtGenerics::centroided(x), continuous = x@continuous,
        runs = unique(as.character(Cardinal::run(x))), coordinates = lapply(coordinates, range),
        duplicateCoordinates = sum(duplicated(coordinates)),
        pointerBytes = as.numeric(object.size(x)), massBackend = class(Cardinal::mz(x)),
        intensityBackend = class(Cardinal::intensity(x)),
        instrument = "Full centroided negative-ion timsTOF acquisition; user confirmed",
        nominalResolvingPower = 40000, samplePixels = indices
    )
    saveRDS(list(info = info, targets = panel, spectra = spectra), file.path(directory, "prepared.rds"))
    phase7WriteReport(capture.output(dput(info)), "docs/Cardinal-migration/phase7-dataset.txt")
    panel
}

phase7InputChecksums <- function(path) {
    paths <- c(path, sub("[.]imzML$", ".ibd", path))
    data.frame(
        File = basename(paths), Bytes = file.size(paths),
        SHA256 = vapply(paths, function(file) {
            toupper(digest::digest(file = file, algo = "sha256"))
        }, character(1)), row.names = NULL
    )
}

phase7DiskCounters <- function() {
    # These are physical-device counters for the whole machine, including other
    # applications. Windows cache hits need not appear as physical disk reads.
    counters <- ps::ps_disk_io_counters()
    vapply(c("read_bytes", "write_bytes"), function(name) sum(counters[[name]], na.rm = TRUE), numeric(1))
}

phase7Stage <- function(directory, stage) {
    writeLines(stage, file.path(directory, "stage.txt"))
}

phase7Measure <- function(root, path, config, directory) {
    suppressPackageStartupMessages(library(moleculaR))
    stage <- function(value) phase7Stage(directory, value)
    warnings <- character()
    withCallingHandlers(
        {
            stage("import")
            diskBefore <- phase7DiskCounters()
            importTime <- system.time(x <- readMsi(path, memory = FALSE, verbose = FALSE))
            importDisk <- phase7DiskCounters() - diskBefore
            total <- nrow(Cardinal::pixelData(x))
            pixels <- if (is.na(config$pixels)) {
                seq_len(total)
            } else {
                unique(round(seq(1, total, length.out = min(config$pixels, total))))
            }
            if (length(pixels) < total) x <- x[pixels]
            n <- length(pixels)
            panel <- utils::read.csv(file.path(dirname(directory), "targets.csv"))
            masses <- head(panel$mz, config$targets)
            widths <- head(panel$fwhm, config$targets)
            backend <- if (config$workers == 1L) {
                BiocParallel::SerialParam()
            } else {
                BiocParallel::SnowParam(config$workers, type = "SOCK", progressbar = FALSE)
            }
            cache <- if (config$mode == "cache-hit") new.env(parent = emptyenv()) else NULL
            if (!is.null(cache)) {
                stage("cache-warmup")
                invisible(moleculaR:::.msiExtractIons(x, masses, widths,
                    chunkSize = config$chunk, cache = cache
                ))
            }
            invisible(gc())
            stage("extraction")
            diskBefore <- phase7DiskCounters()
            memoryBefore <- ps::ps_memory_info()[["rss"]]
            extractionTime <- system.time({
                values <- if (config$mode == "single") {
                    Matrix::Matrix(vapply(seq_along(masses), function(j) {
                        moleculaR:::.msiExtractIon(x, masses[j], widths[j])
                    }, numeric(n)), sparse = TRUE)
                } else {
                    moleculaR:::.msiExtractIons(x, masses, widths,
                        chunkSize = config$chunk, BPPARAM = backend, cache = cache
                    )
                }
            })
            extractionDisk <- phase7DiskCounters() - diskBefore
            stage("validation")
            referencePath <- file.path(dirname(directory), "reference.rds")
            difference <- 0
            if (config$id == "batch-r1") {
                saveRDS(values, referencePath, compress = FALSE)
            } else {
                reference <- readRDS(referencePath)[pixels, , drop = FALSE]
                common <- seq_len(min(ncol(reference), ncol(values)))
                difference <- max(abs(values[, common, drop = FALSE] - reference[, common, drop = FALSE]))
                stopifnot(difference == 0)
            }
            # Analytic check independent of the extraction workers, for every panel.
            selected <- unique(round(seq(1, n, length.out = min(128L, n))))
            spectrum <- lapply(selected, function(i) moleculaR:::.msiSpectrumVectors(x, i))
            analytic <- vapply(seq_along(masses), function(j) {
                sigma <- widths[j] / (2 * sqrt(2 * log(2)))
                vapply(spectrum, function(s) {
                    delta <- s$mz - masses[j]
                    inside <- abs(delta) <= 3 * sigma
                    sum(s$intensity[inside] * exp(-(delta[inside] / sigma)^2 / 2))
                }, numeric(1))
            }, numeric(length(selected)))
            analyticDifference <- max(abs(analytic - as.matrix(values[selected, , drop = FALSE])))
            stopifnot(analyticDifference < 1e-8, all(Matrix::colSums(values > 0) > 0))
            saveRDS(list(values = values, pixels = pixels), file.path(directory, "result.rds"), compress = FALSE)
            # Single searches use Cardinal's configured partitioning; the explicit
            # batch outer-block limit is not passed to that API.
            reportedChunk <- if (config$mode == "single") NULL else config$chunk
            report <- data.frame(
                id = config$id, mode = config$mode, replicate = config$replicate,
                pixels = n, targets = length(masses), chunkSize = if (is.null(reportedChunk)) NA else reportedChunk,
                effectiveChunkSize = moleculaR:::.msiBatchChunkSize(n, reportedChunk, x), workers = config$workers,
                importSeconds = unname(importTime["elapsed"]),
                extractionSeconds = unname(extractionTime["elapsed"]),
                extractionUserSeconds = unname(extractionTime["user.self"]),
                resultBytes = as.numeric(object.size(values)), positivePairs = length(values@x),
                pointerBytes = as.numeric(object.size(x)), rssBeforeExtraction = memoryBefore,
                peakProcessWorkingSetBytes = ps::ps_memory_info()[["peak_wset"]],
                systemImportReadBytes = importDisk[["read_bytes"]],
                systemExtractionReadBytes = extractionDisk[["read_bytes"]],
                systemExtractionWriteBytes = extractionDisk[["write_bytes"]],
                maxReferenceDifference = difference, maxAnalyticDifference = analyticDifference,
                backed = methods::is(Cardinal::intensity(x), "matter"),
                warnings = paste(unique(warnings), collapse = " | ")
            )
            stage("finished")
            report
        },
        warning = function(w) {
            warnings <<- c(warnings, conditionMessage(w))
            invokeRestart("muffleWarning")
        }
    )
}

phase7Run <- function(config, root, path, directory) {
    runDirectory <- file.path(directory, config$id)
    dir.create(runDirectory, recursive = TRUE, showWarnings = FALSE)
    process <- callr::r_bg(
        function(root, path, config, directory) {
            source(file.path(root, "docs/Cardinal-migration/phase7-helpers.R"))
            phase7Measure(root, path, config, directory)
        }, list(root, path, config, runDirectory),
        libpath = .libPaths(),
        stdout = file.path(runDirectory, "stdout.log"), stderr = file.path(runDirectory, "stderr.log"),
        env = c(
            LC_ALL = "C", RENV_CONFIG_AUTOLOADER_ENABLED = "FALSE",
            R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep)
        ), supervise = TRUE
    )
    handle <- ps::ps_handle(process$get_pid())
    samples <- list()
    while (process$is_alive()) {
        stageFile <- file.path(runDirectory, "stage.txt")
        stage <- if (file.exists(stageFile)) paste(readLines(stageFile, warn = FALSE), collapse = "") else "startup"
        handles <- c(list(handle), tryCatch(ps::ps_children(handle, recursive = TRUE), error = function(e) list()))
        rss <- vapply(handles, function(h) tryCatch(ps::ps_memory_info(h)[["rss"]], error = function(e) 0), numeric(1))
        samples[[length(samples) + 1L]] <- data.frame(stage = stage, rss = sum(rss), processes = length(handles))
        # File-backed stdout/stderr can be immediately ready on Windows. Sleep
        # explicitly so the observer cannot spin and compete with the benchmark.
        Sys.sleep(0.5)
    }
    report <- process$get_result()
    samples <- do.call(rbind, samples)
    utils::write.csv(samples, file.path(runDirectory, "memory-samples.csv"), row.names = FALSE)
    report$maxSampledProcessTreeRssBytes <- max(samples$rss)
    extracting <- samples$stage == "extraction"
    report$maxSampledExtractionTreeRssBytes <- if (any(extracting)) max(samples$rss[extracting]) else NA_real_
    report$maxObservedProcesses <- max(samples$processes)
    report
}
