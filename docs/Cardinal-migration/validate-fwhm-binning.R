.libPaths(c(file.path(getwd(), "renv/library/cardinal-migration"), .libPaths()))
Sys.setenv(RENV_CONFIG_AUTOLOADER_ENABLED = "FALSE")
pkgload::load_all(".", quiet = TRUE)
cat("Cardinal", as.character(utils::packageVersion("Cardinal")), "\n")
results <- testthat::test_local(".",
    filter = "binByFwhm|array-diagnostics-and-is|aggregateSpectrum|public-api",
    reporter = "summary", stop_on_failure = TRUE)
counts <- as.data.frame(results)
write.csv(counts[, c("file", "test", "nb", "failed", "skipped", "error", "warning", "passed")],
    "docs/Cardinal-migration/fwhm-binning-test-results.csv", row.names = FALSE)
