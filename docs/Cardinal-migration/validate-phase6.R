# Build/check the source archive with no legacy spectral packages available.
# Rscript --vanilla docs/Cardinal-migration/validate-phase6.R
# Existing dependencies are copied only when absent from ignored private storage.
# Original project/global libraries are never edited or uninstalled.
sourceLibrary <- normalizePath("renv/library/cardinal-migration", winslash = "/")
privateLibrary <- file.path(getwd(), "renv/local/phase6-library")
dir.create(privateLibrary, recursive = TRUE, showWarnings = FALSE)
privateLibrary <- normalizePath(privateLibrary, winslash = "/")
packages <- list.dirs(sourceLibrary, recursive = FALSE, full.names = TRUE)
packages <- packages[!basename(packages) %in% c("MALDIquant", "MALDIquantForeign", "moleculaR") &
                     !startsWith(basename(packages), "00LOCK")]
for (package in packages) {
    destination <- file.path(privateLibrary, basename(package))
    if (!dir.exists(destination) && !file.copy(package, privateLibrary, recursive = TRUE)) {
        stop("Could not prepare isolated dependency: ", basename(package))
    }
}
.libPaths(c(privateLibrary, .Library), include.site = FALSE)
stopifnot(!any(c("MALDIquant", "MALDIquantForeign") %in%
              rownames(installed.packages(lib.loc = .libPaths()))))
stopifnot(!requireNamespace("MALDIquant", quietly = TRUE),
          !requireNamespace("MALDIquantForeign", quietly = TRUE))
output <- file.path(getwd(), "renv/local/phase6-check")
dir.create(output, recursive = TRUE, showWarnings = FALSE)
environment <- c(RENV_CONFIG_AUTOLOADER_ENABLED = "FALSE", LC_ALL = "C", LANG = "C",
    R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep),
    R_LIBS_USER = privateLibrary, R_LIBS_SITE = "", `_R_CHECK_FORCE_SUGGESTS_` = "true")
writeReport <- function(result, name) {
    text <- c(result$stdout, result$stderr)
    lines <- unlist(strsplit(gsub("\r", "", text, fixed = TRUE), "\n", fixed = TRUE))
    while (length(lines) && !nzchar(trimws(tail(lines, 1L)))) lines <- head(lines, -1L)
    writeLines(sub("[ \t]+$", "", lines), file.path("docs/Cardinal-migration", name))
}
versions <- vapply(c("Cardinal", "matter", "BiocParallel", "ProtGenerics", "S4Vectors",
    "rmarkdown", "knitr", "testthat"), function(p) as.character(packageVersion(p)), character(1))
environmentReport <- c("Phase 6: isolated native-only dependency library", R.version.string,
    paste(names(versions), versions), "MALDIquant: unavailable", "MALDIquantForeign: unavailable",
    capture.output(sessionInfo()))
writeLines(sub("[ \t]+$", "", environmentReport), "docs/Cardinal-migration/phase6-environment.txt")
build <- callr::rcmd("build", c("--no-manual", normalizePath(getwd(), winslash = "/")),
    wd = output, libpath = .libPaths(), env = environment, fail_on_status = FALSE)
writeReport(build, "package-build.txt")
cat(build$stdout, build$stderr, sep = "\n")
if (build$status != 0L) stop("Native-only source archive build failed.")
archives <- list.files(output, "^moleculaR_.*[.]tar[.]gz$", full.names = TRUE)
archive <- archives[which.max(file.info(archives)$mtime)]
check <- callr::rcmd("check", c("--no-manual", archive), wd = output,
    libpath = .libPaths(), env = environment, fail_on_status = FALSE)
writeReport(check, "package-check.txt")
cat(check$stdout, check$stderr, sep = "\n")
if (check$status != 0L) stop("Native-only archive check failed; inspect package-check.txt.")
cat("Validated built package, tests, examples and vignette with no legacy packages.\n")
