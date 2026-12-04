# moleculaR documentation for projects and AI agents

Source package version: **0.9.7**.

Copy this entire directory into a project to retain relative links and vignette figures. No R installation is needed to read the exported Markdown.

Start with the walkthrough, then consult the relevant function reference for arguments, defaults, return values, restrictions and examples. The reference includes every current help topic, including package-level documentation, S3 methods, internal helpers and compatibility APIs. A topic being documented does not make it an exported public API; the table below identifies exports.

These files reproduce the source documentation; they are not an independent specification or proof that every edge case is documented. When executing analyses, match the installed package version to this snapshot. Inspect function details before assuming that older compatibility names preserve their historical data representations.

## Vignettes

- [moleculaR-walkthrough](vignettes/moleculaR-walkthrough.md)

The vignette was evaluated during export. Its output and figures are included; chunks marked eval=FALSE remain illustrative code and were not executed. Older archived vignettes and backup sources are excluded to avoid mixing historical and current behavior.

## Function and package reference

| Topic | Help aliases | Exported aliases |
| --- | --- | --- |
| [CPPM](reference/CPPM.md) | `CPPM` | `CPPM` |
| [MPM](reference/MPM.md) | `MPM` | `MPM` |
| [aggregateSpectrum](reference/aggregateSpectrum.md) | `aggregateSpectrum` | `aggregateSpectrum` |
| [analytePointPattern](reference/analytePointPattern.md) | `analytePointPattern` | `analytePointPattern` |
| [batchAnalyteSearch](reference/batchAnalyteSearch.md) | `batchAnalyteSearch` | `batchAnalyteSearch` |
| [batchLipidSearch](reference/batchLipidSearch.md) | `batchLipidSearch` | `batchLipidSearch` |
| [binByFwhm](reference/binByFwhm.md) | `binByFwhm` | `binByFwhm` |
| [createHotspotWin](reference/createHotspotWin.md) | `createHotspotWin` | `createHotspotWin` |
| [createSparseMat](reference/createSparseMat.md) | `createSparseMat` | `createSparseMat` |
| [createSpatialWindow](reference/createSpatialWindow.md) | `createSpatialWindow` | `createSpatialWindow` |
| [.bw.scott2](reference/dot-bw.scott2.md) | `.bw.scott2` | (none) |
| [.bw.spAutoCorr](reference/dot-bw.spAutoCorr.md) | `.bw.spAutoCorr` | `.bw.spAutoCorr` |
| [.erosion](reference/dot-erosion.md) | `.erosion` | (none) |
| [.getMaxCurve](reference/dot-getMaxCurve.md) | `.getMaxCurve` | (none) |
| [.kneedle](reference/dot-kneedle.md) | `.kneedle` | (none) |
| [downloadExData](reference/downloadExData.md) | `downloadExData` | `downloadExData` |
| [dsc](reference/dsc.md) | `dsc` | `dsc` |
| [estimateFwhm](reference/estimateFwhm.md) | `estimateFwhm` | `estimateFwhm` |
| [evalSpatialExpr](reference/evalSpatialExpr.md) | `evalSpatialExpr` | `evalSpatialExpr` |
| [filterDuplicates](reference/filterDuplicates.md) | `filterDuplicates` | `filterDuplicates` |
| [filterPeaks](reference/filterPeaks.md) | `filterPeaks` | `filterPeaks` |
| [focusPlot](reference/focusPlot.md) | `focusPlot` | `focusPlot` |
| [fwhm](reference/fwhm.md) | `fwhm` | `fwhm` |
| [gaussWeight](reference/gaussWeight.md) | `gaussWeight` | `gaussWeight` |
| [getFwhm](reference/getFwhm.md) | `getFwhm` | `getFwhm` |
| [im2spp](reference/im2spp.md) | `im2spp` | `im2spp` |
| [initLipidSearch](reference/initLipidSearch.md) | `initLipidSearch` | `initLipidSearch` |
| [ionImage2spp](reference/ionImage2spp.md) | `ionImage2spp` | `ionImage2spp` |
| [kneePoint](reference/kneePoint.md) | `kneePoint` | `kneePoint` |
| [lipidSearchList](reference/lipidSearchList.md) | `lipidSearchList` | `lipidSearchList` |
| [loadSwissDB](reference/loadSwissDB.md) | `loadSwissDB` | `loadSwissDB` |
| [molProbMap](reference/molProbMap.md) | `molProbMap` | `molProbMap` |
| [moleculaR](reference/moleculaR.md) | `moleculaR-package`, `moleculaR` | (none) |
| [mse](reference/mse.md) | `mse` | `mse` |
| [ncc](reference/ncc.md) | `ncc` | `ncc` |
| [normalizeIntensity](reference/normalizeIntensity.md) | `normalizeIntensity` | `normalizeIntensity` |
| [plot.molProbMap](reference/plot.molProbMap.md) | `plot.molProbMap` | (none) |
| [plotAnalyte](reference/plotAnalyte.md) | `plotAnalyte` | `plotAnalyte` |
| [plotImg](reference/plotImg.md) | `plotImg` | `plotImg` |
| [probMap](reference/probMap.md) | `probMap` | `probMap` |
| [readCentrData](reference/readCentrData.md) | `readCentrData` | `readCentrData` |
| [readExampleData](reference/readExampleData.md) | `readExampleData` | `readExampleData` |
| [readMsi](reference/readMsi.md) | `readMsi` | `readMsi` |
| [readSingleSpect](reference/readSingleSpect.md) | `readSingleSpect` | `readSingleSpect` |
| [recreateExData](reference/recreateExData.md) | `recreateExData` | `recreateExData` |
| [runShiny](reference/runShiny.md) | `runShiny` | `runShiny` |
| [searchAnalyte](reference/searchAnalyte.md) | `searchAnalyte` | `searchAnalyte` |
| [shrinkData](reference/shrinkData.md) | `shrinkData`, `.shrinkData` | `shrinkData`, `.shrinkData` |
| [simulatespp](reference/simulatespp.md) | `simulatespp` | `simulatespp` |
| [sparseIntensityMatrix](reference/sparseIntensityMatrix.md) | `sparseIntensityMatrix` | `sparseIntensityMatrix` |
| [spp2im](reference/spp2im.md) | `spp2im` | `spp2im` |
| [subsetAnalytes](reference/subsetAnalytes.md) | `subsetAnalytes` | `subsetAnalytes` |
| [superimposeAnalytes](reference/superimposeAnalytes.md) | `superimposeAnalytes` | `superimposeAnalytes` |
| [superimposeNoise](reference/superimposeNoise.md) | `superimposeNoise` | `superimposeNoise` |
| [transformIntensity](reference/transformIntensity.md) | `transformIntensity` | `transformIntensity` |
| [useDefaultFwhm](reference/useDefaultFwhm.md) | `useDefaultFwhm` | `useDefaultFwhm` |

## Provenance and regeneration

Generated from the checkout's man/*.Rd and current vignettes/*.Rmd. See [manifest.csv](manifest.csv) for source paths, source MD5 hashes and output paths, and [environment.txt](environment.txt) for the rendering environment. External package help links require internet access; local moleculaR help links stay within this directory.

From the repository root, regenerate source help after code/documentation changes, then rebuild this export:

```sh
Rscript --vanilla docs/Cardinal-migration/document-package.R
Rscript --vanilla docs/export-documentation.R
```

Do not edit generated Markdown directly. Regeneration requires the package dependencies, pkgload, rmarkdown, knitr and Pandoc. It evaluates the current vignettes and copies their figure assets.
