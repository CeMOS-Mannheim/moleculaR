# CPPM: Create a collective projection probability map directly from MSI data

Source: `man/CPPM.Rd` | Package: moleculaR 0.9.7

## Create a collective projection probability map directly from MSI data

### Description

Extract a group of analytes and calculate their collective probability map in one call. Supply either target masses or a selected SwissLipids database. CPPM performs one shared batch extraction, removes repeated target masses by default, standardizes each retained analyte by default, and calls [`probMap()`](probMap.md) on the combined point pattern.

### Usage

``` R
CPPM(
  spData,
  fwhmObj,
  m = NULL,
  spwin = NA,
  wMethod = "Gaussian",
  verifiedMasses = NA,
  confirmedOnly = FALSE,
  standardize = TRUE,
  deduplicate = TRUE,
  numCores = 1L,
  chunkSize = NULL,
  BPPARAM = NULL,
  cache = NULL,
  verbose = TRUE,
  sldb = NULL,
  adduct = c("M-H", "M+H", "M+Na", "M+K"),
  ...
)
```

### Arguments

|  |  |
|----|----|
| `spData` | A known-centroided Cardinal `MSImagingArrays` or `MSImagingExperiment` object. Select one run and spatial z plane, and finish any queued preprocessing, before calling this function. File-backed spectra stay file-backed; a complete spectral matrix is not created. |
| `fwhmObj` | An `fwhm` model returned by [`estimateFwhm()`](estimateFwhm.md), [`useDefaultFwhm()`](useDefaultFwhm.md) or [`fwhm()`](fwhm.md). The batch extractor evaluates this model at each requested mass, including theoretical adduct masses from `sldb`. CPPM does not estimate peak widths from the MSI dataset itself. |
| `m` | A numeric vector of positive finite target m/z values, in Da. `NA` placeholders are skipped, as in [`batchAnalyteSearch()`](batchAnalyteSearch.md). Supply either `m` or `sldb`, not both. Targets are not snapped to observed masses. |
| `spwin` | An optional `spatstat` window of class `owin` containing every acquired pixel centre. By default, [`searchAnalyte()`](searchAnalyte.md) constructs the window from all acquired pixels, including those without target signal. |
| `wMethod` | How to combine measured peaks in the target mass window: `"Gaussian"` (default), `"sum"`, `"mean"` or `"max"`. See [`searchAnalyte()`](searchAnalyte.md) for the inclusive three-sigma window and representation-specific means. |
| `verifiedMasses` | Optional numeric vector of externally verified masses. Filter any annotation table to the intended confidence level before supplying its masses. A matching mass does not establish a chemical identity. |
| `confirmedOnly` | If `TRUE`, retain the target only when its mass matches `verifiedMasses` under the extraction tolerance. Defaults to `FALSE`. |
| `standardize` | If `TRUE` (default), call [`transformIntensity()`](transformIntensity.md) with `method = "z-score"` and its default positive range scaling. This operates separately on each analyte, so a large signal from one analyte does not dominate solely because of its intensity scale. The final intensities lie in the existing positive range, approximately `⁠(0, 1]⁠`; they are not left as negative/positive z-scores. Use `FALSE` to retain extracted intensities. |
| `deduplicate` | If `TRUE` (default), call [`filterDuplicates()`](filterDuplicates.md) before standardization. For each exactly repeated theoretical m/z, keep the first detected analyte and its metadata. This removes repeated mass contributions, not repeated spatial pixel coordinates. It does not resolve isobaric molecules. Use `FALSE` to retain every detected query or lipid annotation. |
| `numCores` | Number of extraction workers, default one (serial). Values above one use the existing cross-platform Snow backend. This does not parallelize `probMap()` or its bandwidth search. |
| `chunkSize` | Optional positive number of pixels per outer extraction block. `NULL` uses Cardinal's configured defaults. See [`batchAnalyteSearch()`](batchAnalyteSearch.md). |
| `BPPARAM` | Optional BiocParallel extraction backend. Leave `numCores` at one when supplying it. Caller-started backends remain running; backends started by extraction are stopped when extraction finishes. |
| `cache` | Optional caller-owned, unlocked environment retaining the last sparse extraction. Repeated identical queries can reuse it, provided the data and backing files are unchanged. Standardization and probability mapping still run on each call; the cache stores extraction results only. |
| `verbose` | If `TRUE` (default), use `cat()` to announce batch extraction, duplicate handling, intensity standardization and probability mapping, followed by a summary. Disabled steps are explicitly identified. `FALSE` suppresses signposts and extraction/bandwidth progress, but not warnings. |
| `sldb` | Optional SwissLipids data frame, normally selected from [`loadSwissDB()`](loadSwissDB.md). With `m = NULL`, CPPM calls [`batchLipidSearch()`](batchLipidSearch.md) on this table and preserves its lipid/adduct metadata. Select the intended lipid group before calling CPPM. No database is loaded or chosen automatically. |
| `adduct` | Adducts to search when `sldb` is supplied: any of `"M-H"`, `"M+H"`, `"M+Na"` and `"M+K"`. Select those appropriate for the acquisition. The default contains all four, matching [`batchLipidSearch()`](batchLipidSearch.md). Do not supply this argument for a numeric mass panel. |
| `...` | Additional arguments passed to [`probMap()`](probMap.md), such as `bw`, `bwMethod`, `seed`, `reference`, `edgeCorrection`, `pvalThreshold`, `pvalCorrection` and `diagPlots`. Mapping defaults come directly from `probMap()`: currently a fixed bandwidth of 2.25 coordinate units. Use `bw = "auto"` or `bwMethod = "scott"` to request automatic selection. |

### Details

With a mass panel, the default workflow is [`batchAnalyteSearch()`](batchAnalyteSearch.md), followed by [`filterDuplicates()`](filterDuplicates.md), [`transformIntensity()`](transformIntensity.md) and [`probMap()`](probMap.md). A database query uses [`batchLipidSearch()`](batchLipidSearch.md) instead of `batchAnalyteSearch()`. The map is calculated from the combined analyte points, not from separately calculated single-analyte maps. All acquired pixels remain part of the extraction window, including those without signal for any requested target.

Both `standardize` and `deduplicate` default to `TRUE`. These choices can change the resulting map relative to mapping the raw batch output. To recover the direct `probMap(batchAnalyteSearch(...))` workflow, set both to `FALSE` and use the same mapping arguments and seed. For lipid queries, repeated exact masses can represent different annotations or adducts; deduplication deliberately keeps only the first detected annotation for each mass.

Standardization requires at least two detected points with varying finite intensities for every retained analyte. Constant or singleton signals raise an error explaining how to disable standardization or revise the target group. Analytes are not silently discarded to make standardization succeed. Undetected targets are omitted by the extractor. If no target survives extraction or annotation filtering, CPPM stops before spatial analysis.

Additional mapping arguments in `...` are passed to [`probMap()`](probMap.md) unchanged. The default bandwidth is currently fixed at 2.25 coordinate units; use `bw = "auto"` or `bwMethod = "scott"` to request automatic selection. Set `seed` for repeatable CSR generation. FWHM estimation, data import and intensity normalization remain explicit preceding steps.

A `reference` point pattern or precomputed `csrMoi` supplied through `...` is used as supplied by `probMap()`. Prepare its intensities consistently with the final collective pattern, particularly when standardization is enabled.

### Value

A `molProbMap` object, ready for `plot(result, what = "MPM")`. The plotting option `"MPM"` also displays collective maps. `result$sppMoi` contains the combined pattern actually used for mapping, including the selected duplicate/standardization treatment and any requested edge erosion. Lipid metadata remains attached for retained annotations. `result$bw` records the bandwidth used. The live MSI dataset is not stored in the map.

### See Also

[`MPM()`](MPM.md), [`batchAnalyteSearch()`](batchAnalyteSearch.md), [`batchLipidSearch()`](batchLipidSearch.md), [`probMap()`](probMap.md)

### Examples

``` R
example <- readExampleData()
masses <- c(760.5851, 788.5447, 788.5447)
# Defaults remove the repeated mass and standardize each retained analyte.
result <- CPPM(example$msData, example$fwhmObj, m = masses,
               seed = 1, verbose = FALSE)
plot(result, what = "MPM")
result$sppMoi$metaData
# Preserve original extracted intensities and every repeated query:
raw <- CPPM(example$msData, example$fwhmObj, m = masses,
            standardize = FALSE, deduplicate = FALSE,
            seed = 1, verbose = FALSE)
# A lipid group can be supplied instead of a numeric mass panel:
# lipids <- loadSwissDB()
# pc <- lipids[lipids$lipidGroup == "PC(x:x)", , drop = FALSE]
# result <- CPPM(example$msData, example$fwhmObj, sldb = pc,
#                adduct = "M+H", seed = 1)
```
