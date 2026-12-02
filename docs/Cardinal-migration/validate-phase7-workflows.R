# Run after benchmark-phase7.R. Uses the actual large-upload Shiny module,
# independent public APIs, native normalization and a bounded legacy footprint.
# No browser/HTTP automation or measured instrumental calibration is implied.
# Add --legacy for the optional footprint comparison in a development library
# containing MALDIquant; it is unnecessary for the native workflows/package.
.libPaths(c(file.path(getwd(), "renv/library/cardinal-migration"), .libPaths()))
root <- normalizePath(getwd(), winslash = "/")
directory <- normalizePath(Sys.getenv("MOLECULAR_PHASE7_DIR",
    unset = file.path(root, "renv/local/phase7")
), winslash = "/", mustWork = TRUE)
path <- normalizePath("data-external/20261030_ZT-0057_neg_met.imzML", winslash = "/")
source("docs/Cardinal-migration/phase7-helpers.R")
manifest <- readRDS(file.path(directory, "manifest.rds"))
if (!identical(manifest$path, path) || !identical(
    manifest$namespaceMd5,
    tools::md5sum(system.file("R", "moleculaR.rdb", package = "moleculaR"))
)) {
    stop("Use a new MOLECULAR_PHASE7_DIR for a different input or installed package, then rerun the extraction benchmark.")
}

measureWorkflow <- function(mode, root, path, directory) {
    source(file.path(root, "docs/Cardinal-migration/phase7-helpers.R"), local = TRUE)
    suppressPackageStartupMessages(library(moleculaR))
    warnings <- character()
    limits <- c(NA_real_, NA_real_)
    panel <- utils::read.csv(file.path(directory, "targets.csv"))
    stamp <- file.info(c(path, sub("[.]imzML$", ".ibd", path)))[, c("size", "mtime")]
    result <- withCallingHandlers(
        {
            if (mode == "shiny") {
                upload <- data.frame(name = basename(rownames(stamp)), datapath = rownames(stamp))
                inputs <- list(
                    imzmlFile = upload, run = "", useRoi = FALSE, pixelSpacing = "1",
                    checkBinary = TRUE, normalization = "none", fwhmSource = "default",
                    fwhmModality = "TIMS-TOF", customMassRes = FALSE, wMethod = "Gaussian",
                    mz = panel$mz[1], mzStr = paste(panel$mz[1:3], collapse = ","),
                    confirmedOnly = FALSE, standardize = FALSE, seed = 1,
                    bandwidthMode = "fixed", bandwidth = 2, lipidView = "class",
                    lipidClass = "PE(x:x)", adducts = "[M-H]-", lipidIon = "[M-H]-",
                    lipidSat = "poly", plotView = "MPM"
                )
                timings <- list()
                maps <- list()
                ownDirectory <- NULL
                shiny::testServer(moleculaR:::.cardinalAnalysisServer, args = list(source = "upload"), {
                    session$flushReact()
                    do.call(session$setInputs, inputs)
                    timings$initialize <<- system.time(session$setInputs(loadData = 1))[["elapsed"]]
                    if (!isTRUE(state$ready)) stop(state$message)
                    stopifnot(
                        state$ready, moleculaR:::.msiNumberOfPixels(state$msData) == 316783L,
                        methods::is(Cardinal::intensity(state$msData), "matter")
                    )
                    ownDirectory <<- state$root
                    limits <<- state$massLimits
                    for (kind in c("single", "batch")) {
                        phase7Stage(directory, paste0("shiny-", kind))
                        # Check the helper even if a future UI renames its button.
                        timings[[kind]] <<- system.time(actual <- moleculaR:::.shinyAnalyze(state, inputs, kind))[["elapsed"]]
                        masses <- if (kind == "single") {
                            inputs$mz
                        } else {
                            as.numeric(strsplit(inputs$mzStr, ",", fixed = TRUE)[[1]])
                        }
                        expected <- batchAnalyteSearch(state$msData, state$fwhmObj,
                            spwin = state$spwin, m = masses, verbose = FALSE
                        )
                        reference <- probMap(expected, bw = 2, seed = 1, verbose = FALSE)
                        differences <- vapply(c("rhoMoi", "rhoCsr", "hotspotIm", "coldspotIm"), function(field) {
                            max(abs(actual$map[[field]]$v - reference[[field]]$v), na.rm = TRUE)
                        }, numeric(1))
                        stopifnot(
                            all(differences == 0), identical(actual$map$hotspotMask, reference$hotspotMask),
                            identical(actual$map$coldspotMask, reference$coldspotMask)
                        )
                        for (format in c("rds", "csv", "png")) {
                            file <- file.path(directory, paste0("shiny-", kind, ".", format))
                            moleculaR:::.shinySaveAnalysis(actual, file, format)
                            stopifnot(file.size(file) > 0)
                            if (format == "rds") stopifnot(is.null(readRDS(file)$msData))
                            if (format == "csv") stopifnot(nrow(utils::read.csv(file)) == actual$pointPattern$n)
                        }
                        grDevices::pdf(file.path(directory, paste0("shiny-", kind, "-views.pdf")))
                        for (view in c("MPM", "image", "detailed")) moleculaR:::.shinyPlotAnalysis(actual, view)
                        grDevices::dev.off()
                        maps[[kind]] <<- list(
                            points = actual$pointPattern$n,
                            analytes = nrow(actual$pointPattern$metaData), maxDifference = max(differences)
                        )
                    }
                    session$setInputs(loadLipids = 1)
                    stopifnot(identical(state$lipids, loadSwissDB()[, moleculaR:::.shinyLipidColumns(), drop = FALSE]))
                    session$setInputs(renderMPM = 1)
                    stopifnot(!is.null(state$result), grepl("complete", output$message))
                    cached <- state$cache
                    session$setInputs(plotView = "image")
                    stopifnot(identical(cached, state$cache))
                    session$setInputs(mz = panel$mz[2])
                    stopifnot(is.null(state$result), state$ready)
                })
                stopifnot(!dir.exists(ownDirectory))
                data.frame(
                    workflow = mode, pixels = 316783L,
                    initializeSeconds = timings$initialize, singleSeconds = timings$single,
                    batchSeconds = timings$batch, normalizationSeconds = NA_real_,
                    singlePoints = maps$single$points, batchPoints = maps$batch$points,
                    maxDifference = max(maps$single$maxDifference, maps$batch$maxDifference),
                    outputBytes = sum(file.size(file.path(directory, paste0(
                        rep(c("shiny-single", "shiny-batch"), each = 3), ".",
                        rep(c("rds", "csv", "png"), times = 2)
                    ))))
                )
            } else if (mode == "normalization") {
                phase7Stage(directory, "normalization-import")
                x <- readMsi(path, memory = FALSE, verbose = FALSE)
                outfile <- file.path(directory, "tic-normalized.bin")
                phase7Stage(directory, "normalization")
                timing <- system.time(normalized <- normalizeIntensity(x, "TIC", scale = 1, outfile = outfile))
                samples <- unique(round(seq(1, nrow(Cardinal::pixelData(x)), length.out = 128)))
                errors <- vapply(samples, function(i) {
                    before <- moleculaR:::.msiSpectrumVectors(x, i)
                    after <- moleculaR:::.msiSpectrumVectors(normalized, i)
                    stopifnot(identical(before$mz, after$mz), abs(sum(after$intensity) - 1) < 1e-12)
                    max(abs(after$intensity - before$intensity / sum(before$intensity)))
                }, numeric(1))
                stopifnot(max(errors) < 1e-12, methods::is(Cardinal::intensity(normalized), "matter"))
                saveRDS(normalized, file.path(directory, "tic-normalized.rds"))
                data.frame(
                    workflow = mode, pixels = nrow(Cardinal::pixelData(x)),
                    initializeSeconds = NA_real_, singleSeconds = NA_real_, batchSeconds = NA_real_,
                    normalizationSeconds = unname(timing["elapsed"]), singlePoints = NA, batchPoints = NA,
                    maxDifference = max(errors), outputBytes = file.size(outfile)
                )
            } else {
                phase7Stage(directory, "legacy-footprint")
                x <- readMsi(path, memory = FALSE, verbose = FALSE)
                indices <- unique(round(seq(1, nrow(Cardinal::pixelData(x)), length.out = 25000)))
                subset <- x[indices]
                coordinates <- as.data.frame(Cardinal::coord(subset))
                legacy <- lapply(seq_along(indices), function(i) {
                    s <- moleculaR:::.msiSpectrumVectors(subset, i)
                    MALDIquant::createMassPeaks(
                        mass = s$mz, intensity = s$intensity,
                        metaData = list(imaging = list(pos = unlist(coordinates[i, ], use.names = FALSE)))
                    )
                })
                # Compare actual stored values before comparing representation size.
                for (i in c(1L, 12500L, 25000L)) {
                    s <- moleculaR:::.msiSpectrumVectors(subset, i)
                    stopifnot(
                        identical(MALDIquant::mass(legacy[[i]]), s$mz),
                        identical(MALDIquant::intensity(legacy[[i]]), s$intensity)
                    )
                }
                utils::write.csv(
                    data.frame(
                        pixels = length(indices),
                        nativeObjectBytes = as.numeric(object.size(subset)),
                        materializedLegacyObjectBytes = as.numeric(object.size(legacy)),
                        legacyVersion = as.character(packageVersion("MALDIquant")),
                        includesOriginalFilePayload = FALSE, includesAlignmentOrGlobalMatrix = FALSE
                    ),
                    file.path(root, "docs/Cardinal-migration/phase7-legacy-footprint.csv"),
                    row.names = FALSE
                )
                data.frame(
                    workflow = mode, pixels = length(indices), initializeSeconds = NA_real_,
                    singleSeconds = NA_real_, batchSeconds = NA_real_, normalizationSeconds = NA_real_,
                    singlePoints = NA, batchPoints = NA, maxDifference = 0,
                    outputBytes = as.numeric(object.size(legacy))
                )
            }
        },
        warning = function(w) {
            warnings <<- c(warnings, conditionMessage(w))
            invokeRestart("muffleWarning")
        }
    )
    stopifnot(identical(stamp, file.info(rownames(stamp))[, c("size", "mtime")]))
    result$peakProcessWorkingSetBytes <- ps::ps_memory_info()[["peak_wset"]]
    result$massMin <- limits[1]
    result$massMax <- limits[2]
    result$warnings <- paste(unique(warnings), collapse = " | ")
    result
}

beforeChecksums <- phase7InputChecksums(path)
saveRDS(beforeChecksums, file.path(directory, "input-checksums-before.rds"))
reports <- list()
modes <- c("shiny", "normalization")
if ("--legacy" %in% commandArgs(trailingOnly = TRUE)) modes <- c(modes, "legacy")
for (mode in modes) {
    saved <- file.path(directory, paste0(mode, "-workflow-report.rds"))
    if (file.exists(saved)) {
        report <- readRDS(saved)
    } else {
        cat("Checking large", mode, "workflow\n")
        flush.console()
        report <- callr::r(measureWorkflow, list(mode, root, path, directory),
            libpath = .libPaths(),
            env = c(
                LC_ALL = "C", RENV_CONFIG_AUTOLOADER_ENABLED = "FALSE",
                R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep)
            )
        )
        saveRDS(report, saved)
    }
    reports[[mode]] <- report
    utils::write.csv(do.call(rbind, reports), "docs/Cardinal-migration/phase7-workflows.csv", row.names = FALSE)
    print(report)
    flush.console()
}
afterChecksums <- phase7InputChecksums(path)
afterChecksums$Unchanged <- beforeChecksums$SHA256 == afterChecksums$SHA256
stopifnot(all(afterChecksums$Unchanged))
utils::write.csv(afterChecksums, "docs/Cardinal-migration/phase7-input-checksums.csv", row.names = FALSE)
