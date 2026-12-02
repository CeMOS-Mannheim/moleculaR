# Join each detected point to its analyte metadata for a portable flat download.
.shinyPointTable <- function(result) {
    if (is.null(result)) {
        stop("There is no current analysis to download.")
    }
    pattern <- result$pointPattern
    metadata <- pattern$metaData[match(pattern$marks$idx, pattern$metaData$idx), , drop = FALSE]
    rownames(metadata) <- NULL
    data.frame(
        x = pattern$x, y = pattern$y, intensity = pattern$marks$intensity,
        metadata, check.names = FALSE
    )
}

# Write the current result in the selected portable data or image format.
.shinySaveAnalysis <- function(result, file, format = c("rds", "csv", "png")) {
    if (is.null(result)) {
        stop("There is no current analysis to download.")
    }
    format <- match.arg(format)
    if (format == "rds") {
        saveRDS(result, file)
    } else if (format == "csv") {
        utils::write.csv(.shinyPointTable(result), file, row.names = FALSE)
    } else {
        grDevices::png(file, width = 1200, height = 1000, res = 130)
        on.exit(grDevices::dev.off(), add = TRUE)
        graphics::plot(result$map, what = "MPM")
    }
    invisible(file)
}
