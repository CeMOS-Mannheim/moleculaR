# createSparseMat: Export aligned Cardinal intensities as a sparse matrix

Source: `man/createSparseMat.Rd` | Package: moleculaR 0.9.7

## Export aligned Cardinal intensities as a sparse matrix

### Description

Explicit interchange utility for workflows needing a pixel-by-feature Matrix matrix. Probability mapping uses Cardinal objects directly.

### Usage

``` R
createSparseMat(x, featureChunkSize = NULL)
```

### Arguments

|  |  |
|----|----|
| `x` | An aligned Cardinal MSImagingExperiment with completed processing. Align or bin MSImagingArrays explicitly with Cardinal first. |
| `featureChunkSize` | Optional feature rows per block; see \[filterPeaks()\]. |

### Value

A \[sparseIntensityMatrix()\] containing a dgCMatrix, the measured shared mass axis and acquisition-order coordinates. Output memory grows with all nonzero spectral values; this is an opt-in whole-data export.
