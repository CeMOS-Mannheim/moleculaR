# Full-acquisition Phase 7 benchmark; run from the repository root.
# Rscript --vanilla docs/Cardinal-migration/benchmark-phase7.R [imzML]
# Resumable completed rows live locally. Set MOLECULAR_PHASE7_DIR to a new
# workspace folder for an independent run or a different installed namespace.
.libPaths(c(file.path(getwd(), "renv/library/cardinal-migration"), .libPaths()))
root <- normalizePath(getwd(), winslash = "/")
source("docs/Cardinal-migration/phase7-helpers.R")
args <- commandArgs(trailingOnly = TRUE)
path <- normalizePath(if (length(args)) {
    args[1]
} else {
    "data-external/20261030_ZT-0057_neg_met.imzML"
}, winslash = "/", mustWork = TRUE)
directory <- Sys.getenv("MOLECULAR_PHASE7_DIR", unset = file.path(root, "renv/local/phase7"))
dir.create(directory, recursive = TRUE, showWarnings = FALSE)
directory <- normalizePath(directory, winslash = "/", mustWork = TRUE)
manifest <- list(
    path = path,
    inputs = file.info(c(path, sub("[.]imzML$", ".ibd", path)))[, c("size", "mtime")],
    namespaceMd5 = tools::md5sum(system.file("R", "moleculaR.rdb", package = "moleculaR")),
    protocol = "phase7-unprofiled-sampled-v2"
)
manifestFile <- file.path(directory, "manifest.rds")
if (file.exists(manifestFile)) {
    if (!identical(manifest, readRDS(manifestFile))) {
        stop("Local Phase 7 results belong to a different dataset or implementation. Use a new result directory.")
    }
} else {
    saveRDS(manifest, manifestFile)
}
if (!file.exists(file.path(directory, "prepared.rds"))) invisible(phase7Prepare(path, directory))
prepared <- readRDS(file.path(directory, "prepared.rds"))
utils::write.csv(prepared$targets, file.path(directory, "targets.csv"), row.names = FALSE)
stopifnot(file.copy(file.path(directory, "targets.csv"),
    "docs/Cardinal-migration/phase7-targets.csv",
    overwrite = TRUE
))
versions <- vapply(
    c("moleculaR", "Cardinal", "matter", "BiocParallel", "ps"),
    function(p) as.character(packageVersion(p)), character(1)
)
phase7WriteReport(capture.output(list(
    R = R.version.string, platform = R.version$platform,
    versions = versions, logicalCpus = ps::ps_cpu_count(),
    memory = ps::ps_system_memory(), disks = ps::ps_disk_partitions(),
    started = format(Sys.time(), tz = "UTC")
)), "docs/Cardinal-migration/phase7-environment.txt")
variant <- function(id, mode = "batch", pixels = NA_integer_, targets = 8L,
                    chunk = 8192L, workers = 1L, replicate = 1L) {
    list(
        id = id, mode = mode, pixels = pixels, targets = targets,
        chunk = chunk, workers = workers, replicate = replicate
    )
}
variants <- list(
    variant("batch-r1"), variant("single-r1", "single", chunk = NULL),
    variant("single-r2", "single", chunk = NULL, replicate = 2L), variant("batch-r2", replicate = 2L),
    variant("batch-r3", replicate = 3L), variant("single-r3", "single", chunk = NULL, replicate = 3L),
    variant("chunk-512", chunk = 512L), variant("chunk-2048", chunk = 2048L),
    variant("chunk-default", chunk = NULL),
    variant("snow-2", workers = 2L), variant("snow-4", workers = 4L),
    variant("pixels-25000", pixels = 25000L), variant("pixels-100000", pixels = 100000L),
    variant("targets-64", targets = 64L), variant("cache-hit", "cache-hit"),
    # Repeat the best observed serial configuration before recommending it.
    variant("default-r2", chunk = NULL, replicate = 2L),
    variant("default-r3", chunk = NULL, replicate = 3L),
    variant("snow4-r2", workers = 4L, replicate = 2L),
    variant("snow4-r3", workers = 4L, replicate = 3L)
)
reports <- list()
for (config in variants) {
    saved <- file.path(directory, config$id, "report.rds")
    if (file.exists(saved)) {
        report <- readRDS(saved)
    } else {
        cat("Measuring", config$id, "\n")
        flush.console()
        report <- phase7Run(config, root, path, directory)
        saveRDS(report, saved)
    }
    reports[[config$id]] <- report
    utils::write.csv(do.call(rbind, reports), "docs/Cardinal-migration/phase7-benchmark.csv", row.names = FALSE)
    print(report[, c("id", "pixels", "targets", "extractionSeconds", "maxSampledProcessTreeRssBytes")])
    flush.console()
}
combined <- do.call(rbind, reports)
groups <- list(
    single = grep("^single-r", combined$id),
    batch8192 = grep("^batch-r", combined$id),
    default = which(combined$id %in% c("chunk-default", "default-r2", "default-r3")),
    snow4 = which(combined$id %in% c("snow-4", "snow4-r2", "snow4-r3"))
)
summary <- do.call(rbind, lapply(names(groups), function(name) {
    rows <- combined[groups[[name]], ]
    data.frame(
        configuration = name, runs = nrow(rows),
        medianSeconds = median(rows$extractionSeconds),
        minSeconds = min(rows$extractionSeconds), maxSeconds = max(rows$extractionSeconds),
        medianProcessPeakBytes = median(rows$peakProcessWorkingSetBytes),
        medianTreePeakBytes = median(rows$maxSampledProcessTreeRssBytes),
        medianExtractionTreePeakBytes = median(rows$maxSampledExtractionTreeRssBytes)
    )
}))
utils::write.csv(summary, "docs/Cardinal-migration/phase7-summary.csv", row.names = FALSE)
cat("All Phase 7 extraction variants validated.\n")
