# Regenerate all public help, exports and collation for Phase 6.
.libPaths(c(file.path(getwd(), "renv/library/cardinal-migration"), .libPaths()))
roxygen2::roxygenize(".", roclets=c("rd", "namespace", "collate"))
