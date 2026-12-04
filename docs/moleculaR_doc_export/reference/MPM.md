# MPM: Create a molecular probability map directly from MSI data

Source: `man/MPM.Rd` | Package: moleculaR 0.9.7

## Create a molecular probability map directly from MSI data

### Description

Detect one target mass and calculate its molecular probability map in one call. Supply a native Cardinal dataset and an FWHM model that you have already estimated or selected. MPM reads the target width from that model, extracts the analyte point pattern with [`searchAnalyte()`](searchAnalyte.md), and passes the pattern to [`probMap()`](probMap.md).

### Usage

``` R
MPM(
  spData,
  fwhmObj,
  m,
  spwin = NA,
  wMethod = "Gaussian",
  verifiedMasses = NA,
  confirmedOnly = FALSE,
  metaData = list(),
  verbose = TRUE,
  ...
)
```

### Arguments

|  |  |
|----|----|
| `spData` | A known-centroided Cardinal `MSImagingArrays` or `MSImagingExperiment` object. Select one run and spatial z plane, and finish any queued preprocessing, before calling this function. File-backed spectra stay file-backed; a complete spectral matrix is not created. |
| `fwhmObj` | An `fwhm` model returned by [`estimateFwhm()`](estimateFwhm.md), [`useDefaultFwhm()`](useDefaultFwhm.md) or [`fwhm()`](fwhm.md). The model is evaluated at `m` using [`getFwhm()`](getFwhm.md). MPM does not estimate peak widths from the MSI dataset itself. |
| `m` | One positive, finite target m/z value, in Da. The target is used as supplied and is not snapped to the nearest observed mass. |
| `spwin` | An optional `spatstat` window of class `owin` containing every acquired pixel centre. By default, [`searchAnalyte()`](searchAnalyte.md) constructs the window from all acquired pixels, including those without target signal. |
| `wMethod` | How to combine measured peaks in the target mass window: `"Gaussian"` (default), `"sum"`, `"mean"` or `"max"`. See [`searchAnalyte()`](searchAnalyte.md) for the inclusive three-sigma window and representation-specific means. |
| `verifiedMasses` | Optional numeric vector of externally verified masses. Filter any annotation table to the intended confidence level before supplying its masses. A matching mass does not establish a chemical identity. |
| `confirmedOnly` | If `TRUE`, retain the target only when its mass matches `verifiedMasses` under the extraction tolerance. Defaults to `FALSE`. |
| `metaData` | Optional named list of target identifiers passed unchanged to [`searchAnalyte()`](searchAnalyte.md), for example `list(label = "target of interest")`. |
| `verbose` | If `TRUE` (default), print readable progress signposts with `cat()` as the target width is evaluated, the point pattern is extracted, and the probability map is calculated. `FALSE` suppresses these signposts and bandwidth-selection progress, while retaining scientific warnings. |
| `...` | Additional arguments passed to [`probMap()`](probMap.md), such as `bw`, `bwMethod`, `seed`, `reference`, `edgeCorrection`, `pvalThreshold`, `pvalCorrection` and `diagPlots`. Mapping defaults come directly from `probMap()`: currently a fixed bandwidth of 2.25 coordinate units. Use `bw = "auto"` or `bwMethod = "scott"` to request automatic selection. |

### Details

The function performs the same extraction and statistical calculations as `probMap(searchAnalyte(m, getFwhm(fwhmObj, m), spData), ...)`, with the supplied extraction options applied to `searchAnalyte()`. There is no intensity standardization or automatic normalization. To compare repeated runs, supply the same `seed` and the same mapping settings.

If extraction finds no positive signal, or annotation confirmation removes the target, MPM stops with a clear error before attempting spatial analysis. The existing warning about fewer than 100 detected points is retained.

### Value

A `molProbMap` object, ready for `plot(result, what = "MPM")`. `result$sppMoi` contains the point pattern actually used for mapping; optional edge correction can erode its window. `result$bw` records the fixed or selected bandwidth. The dataset itself is not stored in the result.

### See Also

[`CPPM()`](CPPM.md), [`searchAnalyte()`](searchAnalyte.md), [`probMap()`](probMap.md)

### Examples

``` R
example <- readExampleData()
# Use a measured model when available; this example supplies an approximation.
result <- MPM(example$msData, example$fwhmObj, m = 788.5447,
              seed = 1, verbose = FALSE)
plot(result, what = "MPM")
# Inspect the internally extracted pattern and the bandwidth used:
result$sppMoi$n
result$bw
# Automatic bandwidth selection can be requested explicitly:
# result <- MPM(example$msData, example$fwhmObj, m = 788.5447,
#               bw = "auto", seed = 1)
```
