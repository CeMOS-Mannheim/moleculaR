<p align="center"><img src="extras/moleculaR-icon1.svg" width="320"></p>

# moleculaR

Spatial probabilistic mapping of metabolite ensembles in mass spectrometry imaging.
Cardinal manages native, file-backed MSI spectra; moleculaR supplies molecular
probability maps (MPMs), collective projection probability maps (CPPMs), and
public spectral and spatial utilities.

This `Cardinal-dev` branch replaces the former spectral backend. It targets the
validated R 4.6 / Bioconductor 3.23 environment with Cardinal 3.14.0 and matter
2.14.0. The repository lockfile records exact versions. MALDIquant and
MALDIquantForeign are not runtime or test dependencies.

## Installation

Use R 4.6 and restore the repository environment for reproducible development:

```r
install.packages("renv")
renv::restore()
```

To install this development branch with its Bioconductor dependencies:

```r
install.packages(c("BiocManager", "remotes"))
BiocManager::install(c("Cardinal", "matter", "BiocParallel", "ProtGenerics"),
                     version = "3.23")
remotes::install_github("CeMOS-Mannheim/moleculaR", ref = "Cardinal-dev",
                        build_vignettes = TRUE)
```

## Native MSI to probability map

```r
library(moleculaR)
example <- readExampleData()
msData <- example$msData  # native, file-backed MSImagingArrays
model <- example$fwhmObj
sldb <- loadSwissDB()    # current bundled, filtered SwissLipids snapshot
mass <- 788.5447
analyte <- searchAnalyte(mass, getFwhm(model, mass), msData)
map <- probMap(analyte, seed = 1) # fixed Gaussian bandwidth of 2.25
plot(map, what = "MPM")

# For your own data, keep the matching imzML/ibd files together:
# msData <- readMsi("dataset.imzML", memory = FALSE)

collective <- batchAnalyteSearch(msData, model,
    m = c(760.5851, 788.5447), verbose = FALSE)
collectiveMap <- probMap(collective, seed = 1)
```

`probMap()` defaults to a fixed Gaussian bandwidth of **2.25**, in the spatial
coordinates' units (pixels for a unit grid). This empirical starting point skips
the bandwidth search. Use `bw = "auto"` for the previous Moran's I elbow selection,
`bwMethod = "scott"` for automatic Scott selection, or a numeric `bw` to choose
your own value. Supplying a candidate vector, such as `bw = seq(0.5, 10)`, also
retains automatic selection. Different bandwidths can change hotspot/coldspot
classifications; assess sensitivity for your spatial structures and pixel sizes.
The [bounded comparison](docs/Cardinal-migration/bandwidth-default.md) records
the measured agreement, timing and limitations of the new default.

Plots use **viridis** by default. MPM/CPPM hotspots remain red and coldspots blue,
with dashed contours over a wider white outline to keep them visible across the
intensity range. To recover the previous palette, use
`plot(map, what = "MPM", imageArgs = list(colourPal = "inferno"))`;
`plotImg()` and `plotAnalyte()` also accept `colourPal = "inferno"` directly.

`sldb <- loadSwissDB()` explicitly creates the lipid table in your workspace.
It loads the filtered December 2026 download by default; pass a raw or filtered
TSV path to use another source. The September 2020 snapshot remains bundled for
reference. `?loadSwissDB` explains the Species/abbreviation filters, structural
resolution, aliases and source provenance.

Collective projection probability maps (CPPMs) use `probMap()` on multiple
analytes. The evaluated walkthrough demonstrates explicit SwissLipids searches,
class-specific CPPMs, ion-adduct milieus and saturation groups, including
per-analyte scaling and the policy for repeated theoretical masses.

Arrays retain individual mass axes; shared-axis MSImagingExperiment objects are
also supported. No global sparse matrix or automatic alignment is required.
Select one run/z plane and complete queued Cardinal processing before analysis.
Only positive analyte intensities become detected points, while all acquired
pixels define the tissue domain. `mean` uses observed peaks for arrays and
selected shared feature rows, including zeros, for experiments.

## Public utilities for other workflows

These functions are supported independently of probability mapping:

| Task | Public functions |
|---|---|
| Native input and example data | `readMsi`, `readCentrData`, `readSingleSpect`, `readExampleData`, `recreateExData` |
| Measured and approximate widths | `estimateFwhm`, `useDefaultFwhm`, `getFwhm`, `fwhm` |
| Spectral processing | `normalizeIntensity`, `filterPeaks`, `shrinkData`, `superimposeNoise` |
| Spectral visualization and weighting | `focusPlot`, `gaussWeight` |
| ROI mean, sum and maximum spectra | `aggregateSpectrum` |
| Explicit aligned matrix interchange | `createSparseMat`, `sparseIntensityMatrix` |
| Spatial simulation | `simulatespp`, `createHotspotWin` |
| Images, windows and spatial expressions | `createSpatialWindow`, `ionImage2spp`, `spp2im`, `im2spp`, `evalSpatialExpr` |
| Point-pattern manipulation | `analytePointPattern`, `superimposeAnalytes`, `subsetAnalytes`, `filterDuplicates`, `transformIntensity` |
| Spatial comparison and visualization | `ncc`, `mse`, `dsc`, `plotAnalyte`, `plotImg`, `kneePoint` |
| Lipid metadata | `loadSwissDB`, `initLipidSearch`, `lipidSearchList`, `batchLipidSearch` |

```r
focusPlot(msData, mass, getFwhm(model, mass), pixel = 1)
normalized <- normalizeIntensity(msData, "TIC", scale = 1)
selected <- shrinkData(msData, c(760.5851, mass), model)
noisy <- superimposeNoise(msData, method = "Gaussian", mz = mass,
    fwhm = getFwhm(model, mass), seed = 4)
simulation <- simulatespp(.1, .1, seq_len(10000), radius = 2,
    backgroundLength = 20, seed = 4, sppPlot = FALSE)
```

Normalization returns native data with a new intensity backing file; shrinking
and noise return native arrays with new mass/intensity backing files. Preserve
those files when saving derived objects, or export with Cardinal's writer.
Aligned peak-frequency filtering and sparse export require explicit prior
alignment. Sparse export materializes the requested output and is an optional
interchange step.

For a shared-axis `MSImagingExperiment` with a `region` column in Cardinal's
pixel metadata, compute a reusable ROI spectrum or plot it directly:

```r
spectrum <- aggregateSpectrum(aligned, subset = region == "tumour", method = "mean")
focusPlot(spectrum, mass, getFwhm(model, mass))
# The same selection and calculation through focusPlot:
focusPlot(aligned, mass, getFwhm(model, mass), subset = region == "tumour")
```

Both functions document this workflow and link to each other. `aggregateSpectrum`
also accepts an `owin` through `roi` and an x/y table through `coordinates`;
supplied restrictions are intersected. Means include zero signal across every
selected acquired pixel. Aggregation requires an `MSImagingExperiment` and
requests explicit Cardinal binning/alignment when given `MSImagingArrays`.
Single-pixel `focusPlot` continues to accept either Cardinal representation.

Measured FWHM requires a **separate profile spectrum** or supplied widths.
Centroided datasets, including the bundled crop and full timsTOF acquisition,
do not provide the profiles needed for these steps. The FTICR numerical
calibration remains independent of those examples.

## Shiny and documentation

```r
runShiny("package-app")  # upload and example tabs
runShiny("example-app")  # native reduced example
browseVignettes("moleculaR")
```

The apps use private file-backed session storage and expose run/ROI selection,
normalization, theoretical mass and lipid queries, and CSV/RDS/PNG downloads.
See the [app guide](inst/shiny/www/README.md),
[migration decisions](docs/Cardinal-migration/scientific-decisions.md), and
[Phase 6 report](docs/Cardinal-migration/phase-6.md).

The [Phase 7 report](docs/Cardinal-migration/phase-7.md) covers a full Windows
timsTOF acquisition with 316,783 pixels and 285 million centroid peaks. Default
serial batch extraction is 5.77 times faster than repeated single searches in
the measured eight-target comparison, with identical intensities. It also records
chunk/worker settings, memory and I/O limits, complete Shiny MPM/CPPM checks and
full-acquisition TIC normalization. Spatial mapping retains substantial costs.

The original implementation and historical numerical fixtures remain in Git.
Some native semantics intentionally differ: strict mass windows, array means,
Cardinal normalization defaults, automatic peak selection, and exact-mass noise
insertion. Migration reports describe their numerical scope and limitations.
Cross-platform validation remains deferred; browser/HTTP responsiveness and
full-scale profile/shared-axis processing require separate measurements.

Please cite [Abu Sammour et al., Nature Communications (2023)](https://doi.org/10.1038/s41467-023-37394-z).
Report issues at the [repository](https://github.com/CeMOS-Mannheim/moleculaR/issues).
Licensed under the [MIT license](LICENSE.md).
