

<p align="center"><img src="extras/moleculaR-icon1.svg" width="400"></p>

### Spatial Probabilistic Mapping of Metabolite Ensembles in Mass Spectrometry Imaging

<br />
<br />

The _moleculaR_ R package provides a computational framework that introduces probabilistic mapping
and point-for-point statistical testing of metabolites in tissue via Mass spectrometry imaging.
It enables collective projections of metabolites and consequently spatially-resolved investigation
of ion milieus, lipid pathways or user-defined biomolecular ensembles within the same image.

_moleculaR_ comes pre-loaded with the [SwissLipids database](https://www.swisslipids.org) and with is capable of importing metabolite annotation results from the [METASPACE platform](https://metaspace2020.eu/) to compute FDR-verified _moleculaR_ probabilistic maps (MPMs) and collective projection probabilistic maps (CPPMs). _moleculaR_ could also be deployed and hosted on a centralized server and is equipped with a web-based GUI based on [Shiny](https://www.rdocumentation.org/packages/Shiny/versions/1.7.1). 

For more information about this package and its applications please refer to the [associated published article](https://doi.org/10.1038/s41467-023-37394-z). 

<p align="center"><img src="extras/package.jpg" width="400"></p>

### Installation

This `Cardinal-dev` branch replaces the former spectral backend. It targets the
validated R 4.6 / Bioconductor 3.23 environment with Cardinal 3.14.0 and matter
2.14.0. The repository lockfile records exact versions. MALDIquant and
MALDIquantForeign are not runtime or test dependencies.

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

For a portable Markdown reference for projects and AI agents, see the
[documentation export](docs/moleculaR_doc_export/README.md). It includes all
current function help and the evaluated walkthrough with its figures. Copy the
whole export directory to preserve local links and images.

### FWHM models

When a profile spectrum is unavailable, `estimateFwhm()` uses an approximate
instrument model and reports the assumed instrument and resolving power:

```r
fwhmObj <- estimateFwhm() # FTICR: resolving power 123000 at m/z 249
fwhmObj <- estimateFwhm(modality = "TIMS-TOF") # 40000 at m/z 249
fwhmObj <- estimateFwhm(modality = "TOF-reflector") # 10000 at m/z 249
fwhmObj <- estimateFwhm(userMassRes = c(massRes = 150000, mass = 400))
```

Measured widths are preferable when available: pass a profile spectrum or a
supported list of spectra as `estimateFwhm(s = spectra)`. 

### MPMs and CPPMs directly from MSI data

With a native Cardinal dataset and an FWHM model, `MPM()` and `CPPM()` perform
analyte extraction and probability mapping in one call:

```r
example <- readExampleData()
mpm <- MPM(example$msData, example$fwhmObj, m = 788.5447, seed = 1)
cppm <- CPPM(example$msData, example$fwhmObj,
             m = c(760.5851, 788.5447), seed = 1)
plot(mpm, what = "MPM")
plot(cppm, what = "MPM")
```

`CPPM()` defaults to `deduplicate = TRUE` (keep the first detected annotation
for each exact mass) and `standardize = TRUE` (analyte-wise z-scores followed
by positive range scaling). Set either option to `FALSE` to retain repeated
mass contributions or original extracted intensity scales. It also accepts a
selected SwissLipids table through `sldb` instead of `m`, with an `adduct`
selection. Both functions return `molProbMap` objects, retain the analyzed point
pattern in `$sppMoi`, and forward mapping settings such as `bw` and `seed` to
`probMap()`. Internal steps are announced with `cat()` signposts; use
`verbose = FALSE` to suppress progress output. See `?MPM` and `?CPPM` for the
complete workflow, options and examples.

### MPMs from existing ion images

Use `ionImage2spp()` to convert a plain numeric intensity matrix from any
image provider into a point pattern, then pass it to `probMap()`:

```r
# myMatrix has rows = y and columns = x; no m/z metadata is required
spp <- ionImage2spp(myMatrix, orientation = "yx")
mpm <- probMap(spp, seed = 1)
plot(mpm, what = "MPM")

# Optionally supply mzVal = currentmz or a descriptive label.
# Arrays are also supported: MALDIquant::msiSlices uses [x, y, mass].
# spp <- ionImage2spp(ionArray, slice = 2)
```


### Public utilities for other workflows

Beyond probability mapping, _moleculaR_ provides utilities for peak width measurements and instrument models (`estimateFwhm`, `useDefaultFwhm`, `getFwhm`, `fwhm`), as well as spectral processing, inspection and aggregation (`normalizeIntensity`, `filterPeaks`, `shrinkData`, `superimposeNoise`, `focusPlot`, `gaussWeight`, `aggregateSpectrum`). Spatial simulation is supported by `simulatespp` and `createHotspotWin`; images, windows and spatial expressions by `createSpatialWindow`, `ionImage2spp`, `spp2im`, `im2spp` and `evalSpatialExpr`; and point-pattern manipulation by `analytePointPattern`, `superimposeAnalytes`, `subsetAnalytes`, `filterDuplicates` and `transformIntensity`. Spatial comparisons and visualization are available through `ncc`, `mse`, `dsc`, `plotAnalyte`, `plotImg` and `kneePoint`, while `loadSwissDB` and `batchLipidSearch` support lipid metadata and searches. These functions can be used independently of molecular probability mapping.

For centroided arrays, `aggregateSpectrum` and ROI aggregation in `focusPlot` use temporary diagnostic bins whose resolution is computed from a supplied FWHM model (`fwhmObj`), with explicit grid controls. Internal-standard normalization replaces missing or zero IS factors using the nearest pixel with an observed positive IS in the same run, recording the borrowed factors and their source pixels. The [walkthrough](vignettes/moleculaR-walkthrough.Rmd) describes both workflows.

### Troubleshooting

#### _GDAL_ Dependency on Linux

On Linux-based systems, the R package _terra_ (a dependency of _moleculaR_) requires _GDAL_-related system libraries. 
These may not be pre-installed and could cause installation issues. On Debian-based systems (e.g., Ubuntu), 
you can install the required libraries via:

```r
sudo apt install gdal-bin libgdal-dev
```

Make sure these system dependencies are in place before attempting to install _moleculaR_.

### Data availability

Example MSI data could be downloaded in [imzML](https://ms-imaging.org/imzml/) fomat via [this link](https://metaspace2020.eu/project/abusammour-2021) (not yet public). 

### Vignettes

Vignettes are provided with the package to illustrate basic functionality. You can see all installed vignettes by calling `browseVignettes("moleculaR")`. To read a speficic vignette use, for example, `vignette("moleculaR-walkthrough")` and to view its code use `edit(vignette("moleculaR-walkthrough"))`. 

### _moleculaR_ Shiny-Apps

_moleculaR_ provides two R [Shiny](https://www.rdocumentation.org/packages/Shiny/versions/1.7.1) web apps. `package-app` contains an `Example` section with a reduced 32-by-32 centroided MSI dataset and a `Main` section for uploading a matching centroided [imzML](https://ms-imaging.org/imzml/)/ibd pair to compute Molecular probabilistic Maps (MPMs) and Collective Projection probabilistic Maps (CPPMs). `example-app` provides the example workflow on its own. Both apps use native, file-backed Cardinal data. See the [app guide](inst/shiny/www/README.md) for the available workflows.

```r
runShiny("package-app") # upload and example tabs
runShiny("example-app") # example only
```

### Deplyoing on a Local Server

_moleculaR_ comes pre-loaded with two R Shiny-apps which could also be hosted on a local server by downloading and installing [Shiny Server](https://www.rstudio.com/products/Shiny/Shiny-server/) with which a user could run these apps from a local (or possibly remote) network from their browser. For more info please refer to the [Shiny Server download page](https://www.rstudio.com/products/Shiny/download-server/) and [installation instruction and server management](https://docs.rstudio.com/Shiny-server/#installation). 


### Citing _moleculaR_

Please cite the associated published article [Abu Sammour et al., 2023, Nature Communications](https://doi.org/10.1038/s41467-023-37394-z).


### Contact

You are welcome to:

* submit suggestions and bug-reports at: <https://github.com/CeMOS-Mannheim/moleculaR/issues>
* send a pull request on: <https://github.com/CeMOS-Mannheim/moleculaR/>

### License

See [license document](LICENSE.md).



To bin a loaded Cardinal dataset explicitly, use
`binned <- binByFwhm(msData, fwhmObj)` for either `MSImagingArrays` or
`MSImagingExperiment`. This returns a lazy shared-axis dataset with provisional
half-FWHM spacing at the narrowest modeled relative width (ppm by default).
Use `binsPerFwhm = 4` for quarter-FWHM spacing, or `binUnits = "mz"` for an
absolute grid. Inspect `S4Vectors::metadata(binned)$moleculaRBinning` for the
chosen resolution and ranges. Binning can combine peaks and change subsequent
analyte extraction; the original dataset and backing files remain unchanged.
By default the wrapper only reads masses to infer an omitted range and leaves
intensity access to Cardinal. Supply `massRange` to skip that mass scan, or
`validate = TRUE` to request full original-spectrum validation.
