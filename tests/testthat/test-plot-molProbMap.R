test_that("the default detailed view renders all panels and accepts palette overrides", {
    image <- matrix(1, 16, 16)
    image[5:10, 6:11] <- 20
    map <- suppressWarnings(probMap(ionImage2spp(image), seed = 1, verbose = FALSE))
    grDevices::pdf(tempfile(fileext = ".pdf"), width = 12, height = 12)
    on.exit(grDevices::dev.off(), add = TRUE)
    expect_no_error(plot(map))
    expect_no_error(plot(map, sppArgs = list(colourPal = "inferno"),
                         imageArgs = list(colourPal = "inferno"), ionImage = spp2im(map$sppMoi)))
})
