# Render the current plotting defaults without recomputing saved Phase 7 maps.
# Rscript --vanilla docs/Cardinal-migration/preview-viridis.R [--phase7]
.libPaths(c(file.path(getwd(), "renv/library/cardinal-migration"), .libPaths()))
pkgload::load_all(".", quiet = TRUE)
output <- "renv/local/viridis-preview"
dir.create(output, recursive = TRUE, showWarnings = FALSE)

png_plot <- function(name, draw, width = 1400, height = 900) {
    grDevices::png(file.path(output, name), width = width, height = height, res = 130)
    on.exit(grDevices::dev.off(), add = TRUE)
    draw()
}

# Deliberately illustrative rectangles span dark, middle and bright colors.
# These are visibility guides, not calculated significance regions.
image <- matrix(rep(seq(0, 10, length.out = 100), each = 64), 100, 64, byrow = TRUE)
pattern <- ionImage2spp(image, mzVal = "Palette contrast illustration")
illustration <- structure(list(
    sppMoi = pattern, rhoMoi = spp2im(pattern),
    hotspotpp = list(window = spatstat.geom::owin(c(10, 90), c(8, 28))),
    coldspotpp = list(window = spatstat.geom::owin(c(10, 90), c(36, 56)))
), class = "molProbMap")
png_plot("contour-contrast.png", function() {
    graphics::par(mfrow = c(1, 2))
    for (palette in c("inferno", "viridis")) {
        graphics::plot(illustration, what = "MPM", densityAsBase = TRUE,
            imageArgs = list(colourPal = palette, main = paste(palette, "(illustrative contours)")))
    }
}, width = 1800, height = 800)

example <- readExampleData()
pattern <- searchAnalyte(788.5447, getFwhm(example$fwhmObj, 788.5447), example$msData)
map <- suppressWarnings(probMap(pattern, seed = 1, verbose = FALSE))
before <- serialize(map, NULL)
png_plot("example-comparison.png", function() {
    graphics::par(mfrow = c(1, 2))
    graphics::plot(map, what = "MPM", imageArgs = list(colourPal = "inferno", main = "Previous: inferno"))
    graphics::plot(map, what = "MPM", imageArgs = list(main = "Current default: viridis"))
}, width = 1600, height = 850)
png_plot("example-views.png", function() graphics::plot(map, what = "detailed"), height = 1400)
png_plot("custom-contours.png", function() graphics::plot(map, what = "MPM",
    col.hotspot = "magenta", col.coldspot = "cyan",
    imageArgs = list(main = "Custom contours and matching legend")))
stopifnot(identical(serialize(map, NULL), before))

if ("--phase7" %in% commandArgs(TRUE)) {
    for (kind in c("single", "batch")) {
        path <- paste0("renv/local/phase7/shiny-", kind, ".rds")
        before <- tools::md5sum(path)
        result <- readRDS(path)
        # Exercise the actual Shiny PNG download using the existing saved map.
        moleculaR:::.shinySaveAnalysis(result, file.path(output, paste0("phase7-", kind, ".png")), "png")
        png_plot(paste0("phase7-", kind, "-detail.png"), function() {
            points <- result$pointPattern
            left <- points$x < stats::median(points$x)
            centre <- c(stats::median(points$x[left]), stats::median(points$y[left]))
            graphics::plot(result$map, what = "MPM", densityAsBase = TRUE,
                imageArgs = list(xlim = centre[1] + c(-64, 64), ylim = centre[2] + c(-64, 64),
                                 main = paste("viridis:", kind, "map detail")))
        })
        stopifnot(identical(tools::md5sum(path), before))
        cat("Rendered saved Phase 7", kind, "map and detail\n")
    }
}
cat("Previews:", normalizePath(output, winslash = "/"), "\n")
