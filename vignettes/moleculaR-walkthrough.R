## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(message = FALSE, warning = FALSE, fig.width = 7, fig.height = 5)
library(moleculaR)


## ----example------------------------------------------------------------------
example <- readExampleData()
msData <- example$msData
model <- example$fwhmObj
sldb <- loadSwissDB()
msData
nrow(sldb)


## ----swisslipids--------------------------------------------------------------
head(sldb[, c("Lipid ID", "Abbreviation*", "lipidGroup",
              "numDoubleBond", "chainLength")])
attr(sldb, "swisslipids")


## ----swisslipids-reference, eval=FALSE----------------------------------------
# oldPath <- system.file("extdata", "swisslipids-speciesOnly-sep2020.tsv",
#     package = "moleculaR", mustWork = TRUE)
# oldSldb <- loadSwissDB(oldPath)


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
combined <- filterDuplicates(combined)
combined <- transformIntensity(combined, method = "z-score")
collective <- probMap(combined, bw = 2, seed = 1, verbose = FALSE)
plot(collective, what = "MPM", imageArgs = list(main = "Two-analyte CPPM"))


## ----lipids-------------------------------------------------------------------
gplClasses <- c("LPA(x:x)", "LPC(x:x)", "LPE(x:x)", "LPG(x:x)",
    "LPI(x:x)", "LPS(x:x)", "PA(x:x)", "PC(x:x)", "PE(x:x)",
    "PG(x:x)", "PI(x:x)", "PS(x:x)")
gplDatabase <- sldb[sldb$lipidGroup %in% gplClasses, , drop = FALSE]
lipidHits <- batchLipidSearch(msData, model, sldb = gplDatabase,
    adduct = c("M+H", "M+Na", "M+K"), verifiedMasses = example$mtspc$mz,
    confirmedOnly = TRUE, verbose = FALSE)
head(lipidHits$metaData)
table(lipidHits$metaData$lipidClass)


## ----cppm-class---------------------------------------------------------------
pcHits <- subsetAnalytes(lipidHits, lipidClass == "PC(x:x)")
pcHits <- transformIntensity(filterDuplicates(pcHits), method = "z-score")
pcCppm <- probMap(pcHits, bw = 2, seed = 1, verbose = FALSE)
plot(pcCppm, what = "MPM", imageArgs = list(main = "Phosphatidylcholine CPPM"))


## ----cppm-ion-----------------------------------------------------------------
potassiumHits <- subsetAnalytes(lipidHits, adduct == "M+K")
potassiumHits <- transformIntensity(filterDuplicates(potassiumHits), method = "z-score")
potassiumCppm <- probMap(potassiumHits, bw = 2, seed = 1, verbose = FALSE)
plot(potassiumCppm, what = "MPM", imageArgs = list(main = "Potassium-adduct CPPM"))


## ----cppm-saturation----------------------------------------------------------
unsaturatedHits <- subsetAnalytes(lipidHits, numDoubleBonds >= 2)
unsaturatedHits <- transformIntensity(filterDuplicates(unsaturatedHits), method = "z-score")
unsaturatedCppm <- probMap(unsaturatedHits, bw = 2, seed = 1, verbose = FALSE)
plot(unsaturatedCppm, what = "MPM", imageArgs = list(main = "Polyunsaturated-lipid CPPM"))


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


## ----roi-spectrum-------------------------------------------------------------
roiData <- Cardinal::MSImagingExperiment(
    spectraData = list(intensity = matrix(c(2, 4, 0, 6, 8, 0), nrow = 2)),
    featureData = Cardinal::MassDataFrame(c(100, 101)),
    pixelData = Cardinal::PositionDataFrame(data.frame(x = 1:3, y = 1)),
    centroided = TRUE
)
Cardinal::pixelData(roiData)$region <- c("tumour", "tumour", "other")
roiWindow <- spatstat.geom::owin(c(0.5, 2.5), c(0.5, 1.5))
spectrum <- aggregateSpectrum(roiData, roi = roiWindow,
    subset = region == "tumour", method = "mean")
spectrum$metadata[c("method", "nPixels")]
focusPlot(spectrum, m = 100, fwhm = 0.1)
# The same mean spectrum, computed and plotted in one call:
focusPlot(roiData, m = 100, fwhm = 0.1, roi = roiWindow,
    subset = region == "tumour")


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

