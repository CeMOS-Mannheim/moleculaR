## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(message = FALSE, warning = FALSE, fig.width = 7, fig.height = 5)
library(moleculaR)


## ----example------------------------------------------------------------------
example <- readExampleData()
msData <- example$msData
model <- example$fwhmObj
msData


## ----own-data, eval=FALSE-----------------------------------------------------
# msData <- readMsi("dataset.imzML", memory = FALSE)
# # readCentrData() is also available and now returns a native Cardinal object.
# # Select one run with readMsi(..., run = "sample") when necessary.


## ----widths-------------------------------------------------------------------
getFwhm(model, c(249, 788.5447))
focusPlot(msData, 788.5447, getFwhm(model, 788.5447), pixel = 1)


## ----measured, eval=FALSE-----------------------------------------------------
# profile <- readSingleSpect("profile.tsv", header = FALSE)
# measured <- estimateFwhm(profile, peakMethod = "diff", SNR = 5,
#                          peakSampling = .Machine$integer.max)
# # Supplied widths are another native input:
# # measured <- estimateFwhm(data.frame(mz = peakMasses, fwhm = widths))


## ----single-------------------------------------------------------------------
mass <- 788.5447
analyte <- searchAnalyte(mass, getFwhm(model, mass), msData)
map <- probMap(analyte, bw = 2, seed = 1, verbose = FALSE)
plot(map, what = "MPM")


## ----collective---------------------------------------------------------------
combined <- batchAnalyteSearch(msData, model, m = c(760.5851, mass),
                               verbose = FALSE)
collective <- probMap(combined, bw = 2, seed = 1, verbose = FALSE)
plot(collective, what = "MPM")


## ----lipids, eval=FALSE-------------------------------------------------------
# lipids <- batchLipidSearch(msData, model, sldb = example$sldb,
#     adduct = c("M+H", "M+Na"), verifiedMasses = example$mtspc$mz,
#     confirmedOnly = TRUE)


## ----processing---------------------------------------------------------------
normalized <- normalizeIntensity(msData, "TIC", scale = 1)
selected <- shrinkData(msData, c(760.5851, mass), model)
noisy <- superimposeNoise(msData, method = "Gaussian", mz = mass,
    fwhm = getFwhm(model, mass), seed = 4)


## ----aligned, eval=FALSE------------------------------------------------------
# aligned <- Cardinal::bin(msData, resolution = 10, units = "ppm", method = "sum")
# aligned <- Cardinal::process(aligned)
# filtered <- filterPeaks(aligned, minFreq = 0.01)
# interchange <- createSparseMat(filtered)


## ----simulation---------------------------------------------------------------
simulation <- simulatespp(.1, .1, seq_len(10000), radius = 2,
    backgroundLength = 20, seed = 4, sppPlot = FALSE)
plotAnalyte(simulation)


## ----images-------------------------------------------------------------------
image <- matrix(c(1, 0, NA, 2, 3, 4), nrow = 2)
points <- ionImage2spp(image, orientation = "yx", mzVal = "external image")
points$n


## ----shiny, eval=FALSE--------------------------------------------------------
# runShiny("package-app")
# runShiny("example-app")

