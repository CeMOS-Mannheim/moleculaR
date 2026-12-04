# moleculaR-walkthrough

Source: `vignettes/moleculaR-walkthrough.Rmd` | Evaluated against moleculaR 0.9.7

moleculaR connects native Cardinal mass spectrometry imaging data with
molecular probability maps and collective molecular projections. Its
public spectral, image and spatial utilities also work independently of
probability mapping.

## Import and example data

``` r
example <- readExampleData()
msData <- example$msData
model <- example$fwhmObj
sldb <- loadSwissDB()
msData
```

    ## MSImagingArrays with 1024 spectra 
    ## spectraData(2): intensity, mz
    ## pixelData(3): x, y, run
    ## coord(2): x = 192...223, y = 201...232
    ## runNames(1): example
    ## experimentData(3): spectrumType, spectrumRepresentation, instrumentModel
    ## centroided: TRUE 
    ## continuous: FALSE

``` r
nrow(sldb)
```

    ## [1] 10319

This example is a reduced centroided 32-by-32 glioblastoma crop. It is
suitable for extraction and maps, but cannot supply measured widths.
Keep paired files accessible for the lifetime of a file-backed Cardinal
object.

`sldb` is created explicitly by `sldb <- loadSwissDB()`. It contains the
bundled December 2026 download filtered to Species with an abbreviation,
plus the grouping fields used below. `library(moleculaR)` does not
create an `sldb` object in the workspace. `example$sldb` supplies the
same current database; the example spectra, annotations and historical
crop provenance remain preserved references.

``` r
head(sldb[, c("Lipid ID", "Abbreviation*", "lipidGroup",
              "numDoubleBond", "chainLength")])
```

    ##        Lipid ID Abbreviation* lipidGroup numDoubleBond chainLength
    ## 1 SLM:000001105      FA(18:4)    FA(x:x)             4          18
    ## 2 SLM:000001251       FA(3:0)    FA(x:x)             0           3
    ## 3 SLM:000001252       FA(4:0)    FA(x:x)             0           4
    ## 4 SLM:000001253       FA(6:0)    FA(x:x)             0           6
    ## 5 SLM:000001254       FA(8:0)    FA(x:x)             0           8
    ## 6 SLM:000001255      FA(10:0)    FA(x:x)             0          10

``` r
attr(sldb, "swisslipids")
```

    ## $source
    ## [1] "swisslipids-speciesOnly-dec2026.tsv"
    ## 
    ## $rowsRead
    ## [1] 10319
    ## 
    ## $speciesRows
    ## [1] 10319
    ## 
    ## $excludedBlankAbbreviation
    ## [1] 0
    ## 
    ## $rowsRetained
    ## [1] 10319
    ## 
    ## $invalidUtf8Discarded
    ## [1] 0

For a different download, use
`sldb <- loadSwissDB("path/to/lipids.tsv")`. The September 2020 snapshot
is retained for comparison:

``` r
oldPath <- system.file("extdata", "swisslipids-speciesOnly-sep2020.tsv",
    package = "moleculaR", mustWork = TRUE)
oldSldb <- loadSwissDB(oldPath)
```

Species describes summed lipid-chain composition, such as `PC(34:1)`.
Searching precursor masses cannot establish detailed chain positions or
stereochemistry. The loader removes empty abbreviations because it
parses them into grouping fields; this does not establish chemical
validity. See `?loadSwissDB` for the hierarchy, alias handling, filter
counts and snapshot provenance.

``` r
msData <- readMsi("dataset.imzML", memory = FALSE)
# readCentrData() is also available and now returns a native Cardinal object.
# Select one run with readMsi(..., run = "sample") when necessary.
```

MSImagingArrays retains individual mass axes. MSImagingExperiment
supports a shared axis. Arrays do not need global alignment before
extraction. Select one run and spatial z plane before mapping.
Explicitly execute queued Cardinal preprocessing with
Cardinal::process(); extraction never silently drops it.

## Width models and focused spectrum plots

``` r
getFwhm(model, c(249, 788.5447))
```

    ## [1] 0.00202439 0.02064705

``` r
focusPlot(msData, 788.5447, getFwhm(model, 788.5447), pixel = 1)
```

![](moleculaR-walkthrough_files/figure-gfm/widths-1.png)<!-- -->

FTICR defaults preserve the original numeric calibration; TOF-reflector
and TIMS-TOF use approximate resolving-power models. Use a separate
measured profile when available. Choose its header convention
explicitly.

``` r
profile <- readSingleSpect("profile.tsv", header = FALSE)
measured <- estimateFwhm(profile, peakMethod = "diff", SNR = 5,
                         peakSampling = .Machine$integer.max)
# Supplied widths are another native input:
# measured <- estimateFwhm(data.frame(mz = peakMasses, fwhm = widths))
```

Automatic Cardinal picking can produce different fitted curves from
historical pickers. The half-height calculation and instrument defaults
are preserved. Reduced centroided MSI must never be treated as a
measured profile.

## Single-analyte molecular probability maps (MPMs)

``` r
mass <- 788.5447
map <- MPM(msData, model, m = mass, seed = 1, verbose = FALSE)
analyte <- map$sppMoi # the point pattern extracted internally
plot(map, what = "MPM")
```

![](moleculaR-walkthrough_files/figure-gfm/single-1.png)<!-- -->

`MPM()` reads the target width from the supplied model, calls
`searchAnalyte()` to extract the point pattern, and passes it to
`probMap()`. It returns the same `molProbMap` result as those explicit
calls. The FWHM model must already be estimated or selected; the
convenience function does not estimate widths from centroided MSI. Leave
`verbose = TRUE` (the default) to see `cat()` signposts for the internal
steps. Use `verbose = FALSE` for quiet scripts, while retaining
scientific warnings. Mapping options such as `bw`, `bwMethod`,
`reference`, `pvalThreshold` and `seed` are passed through to
`probMap()`.

Current image and point plots use viridis. Hotspot/coldspot contours
stay red and blue, with a wider white outline underneath for contrast
against the image. For the previous palette, use
`plot(map, what = "MPM", imageArgs = list(colourPal = "inferno"))`.

`probMap()` now uses a fixed Gaussian bandwidth of 2.25 by default,
skipping bandwidth selection. The bandwidth is a standard deviation in
coordinate units: 2.25 pixels on a unit grid, with a physical smoothing
scale that depends on the acquisition’s pixel size. It is an empirical
starting point; changing it may change hotspot/coldspot classifications.
Use `bw = "auto"` to recover the previous Moran’s I elbow selection,
`bwMethod = "scott"` to request Scott selection, or a positive numeric
`bw` to set a fixed value. A numeric vector supplies automatic selection
candidates. The following collective examples retain explicit `bw = 2`
for their established workflow; set the same bandwidth across maps you
compare.

The search interval includes measured peaks within three Gaussian
standard deviations. Gaussian, sum, max and mean aggregation are
available. Array means average measured interval observations;
shared-axis means include selected zero-filled features. All acquired
pixels define the tissue domain, including zero analyte signal; only
positive detections become analyte points.

## Collective projection probability maps (CPPMs)

A CPPM asks about the collective spatial distribution of a chosen set of
analytes, such as a lipid class, ion milieu or saturation group.
Extraction produces a combined marked point pattern; `probMap()` then
applies the same spatial probability-mapping method used for a single
analyte. This combines analyte points before mapping rather than adding
separately calculated MPMs.

### A user-defined mass list

``` r
collective <- CPPM(msData, model, m = c(760.5851, mass),
                    bw = 2, seed = 1, verbose = FALSE)
combined <- collective$sppMoi
plot(collective, what = "MPM", imageArgs = list(main = "Two-analyte CPPM"))
```

![](moleculaR-walkthrough_files/figure-gfm/collective-1.png)<!-- -->

`CPPM()` uses the shared batch extractor. By default,
`deduplicate = TRUE` keeps the first detected annotation for each exact
mass, and `standardize = TRUE` applies
`transformIntensity(..., method = "z-score")` with its positive range
scaling to every retained analyte before mapping. These are explicit
scientific choices: repeated masses no longer contribute repeatedly, and
original signal scales no longer determine each analyte’s relative
contribution. To reproduce mapping of unmodified batch output, set
`deduplicate = FALSE` and `standardize = FALSE`. A constant or singleton
analyte raises a clear error when standardization is enabled; disable it
or revise the group. If no analyte is detected, both convenience
functions stop before attempting a probability map.

Batch queries share spectral reads and can reuse a caller-owned
last-request cache. Sparse extracted query values remain separate from
the MSI backend. Use verifiedMasses and confirmedOnly for externally
filtered annotations.

`transformIntensity(..., method = "z-score")` standardizes each analyte
and, with its default `forceRange = TRUE`, maps the result to a positive
interval before pooling. This limits domination by differences in signal
scale and ionization efficiency. Omit it when absolute intensity
weighting is intended. Empty, singleton or constant-intensity analytes
need attention before this transformation; the bundled examples below
have nonconstant detected signals.

`filterDuplicates()` keeps the first annotation for each exact
theoretical m/z. Here it avoids counting the same mass feature
repeatedly within each chosen group. It does not resolve isobaric
chemistry. Group selection is performed before deduplication so a label
from another group cannot suppress a candidate.

Both MPMs and CPPMs are `molProbMap` objects. `what = "MPM"` selects the
probability-map display for either; it does not change a collective
input into a single-analyte analysis.

### Search the SwissLipids table

The full current database is already in `sldb`. For this tutorial,
screen the glycerophospholipid classes below against positive adducts.
The example’s externally filtered METASPACE masses restrict the
candidates through `confirmedOnly = TRUE`; that confirms a mass match,
not a detailed structure.

``` r
gplClasses <- c("LPA(x:x)", "LPC(x:x)", "LPE(x:x)", "LPG(x:x)",
    "LPI(x:x)", "LPS(x:x)", "PA(x:x)", "PC(x:x)", "PE(x:x)",
    "PG(x:x)", "PI(x:x)", "PS(x:x)")
gplDatabase <- sldb[sldb$lipidGroup %in% gplClasses, , drop = FALSE]
lipidHits <- batchLipidSearch(msData, model, sldb = gplDatabase,
    adduct = c("M+H", "M+Na", "M+K"), verifiedMasses = example$mtspc$mz,
    confirmedOnly = TRUE, verbose = FALSE)
head(lipidHits$metaData)
```

    ##          idx   mzVals mzConfirmed     mode adduct       lipidID sumformula
    ## 1 1796390610 327.1567        TRUE positive    M+H SLM:000055220  C13H25O7P
    ## 2 1796350068 593.3578        TRUE positive   M+Na SLM:000055261  C31H53O7P
    ## 3 1796281644 299.1254        TRUE positive    M+H SLM:000055283  C11H21O7P
    ## 4 1796329428 496.3398        TRUE positive    M+H SLM:000055318 C24H50NO7P
    ## 5 1796194824 518.3217        TRUE positive   M+Na SLM:000055318 C24H50NO7P
    ## 6 1796360734 494.3241        TRUE positive    M+H SLM:000055319 C24H48NO7P
    ##      abbrev numDoubleBonds lipidClass chainLength
    ## 1 LPA(10:0)              0   LPA(x:x)          10
    ## 2 LPA(28:4)              4   LPA(x:x)          28
    ## 3  LPA(8:0)              0   LPA(x:x)           8
    ## 4 LPC(16:0)              0   LPC(x:x)          16
    ## 5 LPC(16:0)              0   LPC(x:x)          16
    ## 6 LPC(16:1)              1   LPC(x:x)          16

``` r
table(lipidHits$metaData$lipidClass)
```

    ## 
    ## LPA(x:x) LPC(x:x) LPE(x:x) LPS(x:x)  PA(x:x)  PC(x:x)  PE(x:x)  PG(x:x) 
    ##        3       28        6        3       13       59       53       12 
    ##  PI(x:x)  PS(x:x) 
    ##        4       30

The result is an `analytePointPattern`. Its `metaData` rows describe
detected mass/adduct candidates, including `lipidClass`, `adduct` and
`numDoubleBonds`. The database column is named `numDoubleBond`; the
search-result field used for subsetting is named `numDoubleBonds`.

### Lipid-class CPPM

`CPPM()` can also take a selected SwissLipids table through `sldb`,
instead of `m`, and call `batchLipidSearch()` internally. Supply the
intended `adduct` and annotation settings explicitly. Lipid metadata
stays attached to retained analytes; the default deduplication retains
only the first annotation at a repeated exact mass. The examples below
use the already extracted `lipidHits` to demonstrate more detailed
grouping and point-pattern control.

``` r
pcHits <- subsetAnalytes(lipidHits, lipidClass == "PC(x:x)")
pcHits <- transformIntensity(filterDuplicates(pcHits), method = "z-score")
pcCppm <- probMap(pcHits, bw = 2, seed = 1, verbose = FALSE)
plot(pcCppm, what = "MPM", imageArgs = list(main = "Phosphatidylcholine CPPM"))
```

![](moleculaR-walkthrough_files/figure-gfm/cppm-class-1.png)<!-- -->

### Ion-milieu CPPM

An ion milieu can group candidates by adduct across the selected lipid
classes. For example, collect potassium adducts; use `"M+Na"` or `"M+H"`
for other ions.

``` r
potassiumHits <- subsetAnalytes(lipidHits, adduct == "M+K")
potassiumHits <- transformIntensity(filterDuplicates(potassiumHits), method = "z-score")
potassiumCppm <- probMap(potassiumHits, bw = 2, seed = 1, verbose = FALSE)
plot(potassiumCppm, what = "MPM", imageArgs = list(main = "Potassium-adduct CPPM"))
```

![](moleculaR-walkthrough_files/figure-gfm/cppm-ion-1.png)<!-- -->

### Saturation-group CPPM

The following group includes candidates with at least two chain double
bonds. Use `numDoubleBonds == 0` for saturated or `numDoubleBonds == 1`
for monounsaturated candidates.

``` r
unsaturatedHits <- subsetAnalytes(lipidHits, numDoubleBonds >= 2)
unsaturatedHits <- transformIntensity(filterDuplicates(unsaturatedHits), method = "z-score")
unsaturatedCppm <- probMap(unsaturatedHits, bw = 2, seed = 1, verbose = FALSE)
plot(unsaturatedCppm, what = "MPM", imageArgs = list(main = "Polyunsaturated-lipid CPPM"))
```

![](moleculaR-walkthrough_files/figure-gfm/cppm-saturation-1.png)<!-- -->

## Spectral utilities outside mapping

``` r
normalized <- normalizeIntensity(msData, "TIC", scale = 1)
selected <- shrinkData(msData, c(760.5851, mass), model)
noisy <- superimposeNoise(msData, method = "Gaussian", mz = mass,
    fwhm = getFwhm(model, mass), seed = 4)
```

Normalization supports TIC, RMS, median, internal standards and aligned
median fold change. Default TIC/RMS scaling follows Cardinal; scale=1
requests division only. For internal-standard normalization, factors are
computed first. A nonzero spectrum with a missing or zero IS borrows the
factor from the nearest pixel with an observed positive IS in the same
run (Euclidean x/y distance, with ties resolved by input order). Only
original observations serve as donors. A run needing replacement but
lacking any usable IS raises an error before writing output. Raw and
applied factors, replacement flags and donor pixel indices are recorded
in `pixelData()`. Empty and all-zero spectra remain unchanged. Frequency
filtering and median fold change require explicit alignment; neither is
part of the default MPM/CPPM workflow.

shrinking retains all observations inside inclusive target windows.
Noise uses summed per-pixel target signals as its reference, then adds a
sampled signal at the exact target (or offset interference) mass. Source
spectra are never rewritten. Derived spectra remain file-backed;
preserve their new files or export them before ending the R session.

``` r
aligned <- Cardinal::bin(msData, resolution = 10, units = "ppm", method = "sum")
aligned <- Cardinal::process(aligned)
filtered <- filterPeaks(aligned, minFreq = 0.01)
interchange <- createSparseMat(filtered)
```

createSparseMat is an explicit whole-output export, with pixel rows and
feature columns. It remains public for other workflows and is
unnecessary for maps. recreateExData exports a portable native pair plus
numeric model/metadata files.

### ROI spectra and focused plots

`aggregateSpectrum()` produces a mean, sum or maximum spectrum for use
in `focusPlot()` or another workflow. For `MSImagingArrays`, it selects
the requested pixels and creates a temporary Cardinal bin view. Pass the
estimated FWHM model as `fwhmObj`; the default resolution is the
smallest predicted FWHM in ppm over the requested mass range, divided by
`binsPerFwhm = 2`. The model is evaluated at 1,025 evenly spaced masses
and any model knots in that range. This diagnostic grid is a provisional
display choice. FWHM describes peak width; it does not estimate mass
accuracy. The default half-FWHM bin spacing uses Cardinal’s half-bin
matching tolerance (one quarter of that FWHM on either side of a
centre). The grid does not recalibrate masses or reconstruct profiles.
Use `binUnits = "mz"` for absolute Da widths, or `binResolution` to
override the model-derived resolution. A `massRange` limits the
diagnostic view; otherwise the range covers all selected spectra. Within
each pixel, observed intensities are summed into bins before averaging,
summing or taking maxima across pixels. The final bin centre covers the
upper range bound even when it is not an exact grid step. Native
half-bin tolerance can include observations just outside the requested
range; metadata records both the requested range and actual centres. The
original data and their files remain unchanged, and MPM/CPPM still
extract from the original axes. No normalization or peak picking is
performed.

``` r
# Inspect the centroided arrays without aligning the analysis dataset.
arraySpectrum <- aggregateSpectrum(msData, fwhmObj = model,
    massRange = mass + c(-0.1, 0.1), method = "mean")
arraySpectrum$metadata$binning
```

    ## $resolution
    ## [1] 13.09032
    ## 
    ## $units
    ## [1] "ppm"
    ## 
    ## $binsPerFwhm
    ## [1] 2
    ## 
    ## $massRange
    ## [1] 788.4447 788.6447
    ## 
    ## $source
    ## [1] "minimum modeled FWHM over diagnostic probes / binsPerFwhm"
    ## 
    ## $gridRange
    ## [1] 788.4447 788.6511
    ## 
    ## $withinSpectrum
    ## [1] "sum"
    ## 
    ## $probes
    ## [1] 1025

``` r
focusPlot(arraySpectrum, m = mass, fwhmObj = model)
```

![](moleculaR-walkthrough_files/figure-gfm/array-roi-spectrum-1.png)<!-- -->

``` r
# Direct aggregation restricts the default bin grid to the displayed focus range.
focusPlot(msData, m = mass, fwhmObj = model, method = "mean")
```

![](moleculaR-walkthrough_files/figure-gfm/array-roi-spectrum-2.png)<!-- -->

For a shared-axis `MSImagingExperiment`, existing feature rows are
retained without further binning. The small example below demonstrates
ROI selection and Cardinal pixel metadata tags:

``` r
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
```

    ## $method
    ## [1] "mean"
    ## 
    ## $nPixels
    ## [1] 2

``` r
focusPlot(spectrum, m = 100, fwhm = 0.1)
```

![](moleculaR-walkthrough_files/figure-gfm/roi-spectrum-1.png)<!-- -->

``` r
# The same mean spectrum, computed and plotted in one call:
focusPlot(roiData, m = 100, fwhm = 0.1, roi = roiWindow,
    subset = region == "tumour")
```

An `owin` selects acquired pixel centres, including the geometry’s holes
and disconnected regions. `coordinates = data.frame(x = ..., y = ...)`
selects exact acquired pairs; `subset = x <= 2 & y == 1` can express
coordinate bounds. All criteria are intersected, and selected pixels
remain in acquisition order. The mean includes zeros and divides by the
full selected pixel count. Empty selections, multiple selected runs and
pending processing raise errors.

`focusPlot()` delegates ROI aggregation to `aggregateSpectrum()` and
uses its centroid status for a stick/line display. Explicitly supplying
`method = "sum"` or `method = "max"` selects that statistic;
`method = "mean"` without restrictions summarizes all pixels. Do not
combine aggregation options with `pixel`. Supplying only `fwhmObj`
derives the target widths and retains single-pixel plotting. For array
aggregation with explicit numeric `fwhm` widths and no model, the widths
are interpolated locally (constant beyond the supplied targets). The
returned aggregate is an ordinary numeric mz/intensity list with
selection metadata; it needs no backing file. Both help pages link to
each other and provide examples of the standalone and direct plotting
workflows.

## Spatial simulation and images

``` r
simulation <- simulatespp(.1, .1, seq_len(10000), radius = 2,
    backgroundLength = 20, seed = 4, sppPlot = FALSE)
plotAnalyte(simulation)
```

![](moleculaR-walkthrough_files/figure-gfm/simulation-1.png)<!-- -->

createHotspotWin also creates central-circle, multiple-circle and donut
domains. Use superimposeAnalytes, subsetAnalytes, filterDuplicates and
transformIntensity for marked point patterns. ncc, mse and dsc compare
spatial images or domains.

``` r
image <- matrix(c(1, 0, NA, 2, 3, 4), nrow = 2)
points <- ionImage2spp(image, orientation = "yx", mzVal = "external image")
points$n
```

    ## [1] 4

Rows=y and columns=x corresponds to orientation=“yx”; “xy” is also
supported. NA denotes an unacquired pixel, while zero is measured
absence of signal. All of these functions are documented public APIs;
use help(functionName).

## Shiny and reproducibility

``` r
runShiny("package-app")
runShiny("example-app")
```

The apps initialize native data with approximate models or a separate
profile TSV, support run/ROI and optional normalization, and export
portable spatial results. Copied inputs and derived files belong to each
session.

This walkthrough uses the repository’s pinned Cardinal environment and a
fixed map bandwidth/seed. Windows validation does not establish
other-platform or large-acquisition performance. Those remain separate
migration acceptance work.
