# readMsi: Read an MSI dataset using Cardinal

Source: `man/readMsi.Rd` | Package: moleculaR 0.9.7

## Read an MSI dataset using Cardinal

### Description

Import an imzML/ibd pair as a native Cardinal object. Spectral data remain file-backed by default. Keep the original files accessible for the lifetime of the object, including after saving or restoring it with R serialization.

### Usage

``` R
readMsi(path, memory = FALSE, as = "MSImagingArrays", run = NULL, ...)
```

### Arguments

|  |  |
|----|----|
| `path` | Path to an imzML file with a paired ibd file of the same stem. |
| `memory` | Logical; load spectra into memory if TRUE (default FALSE). |
| `as` | Cardinal representation: `"MSImagingArrays"` (default), `"MSImagingExperiment"`, or `"auto"`. Requesting a shared-axis representation for unaligned spectra may align or resample them. |
| `run` | Optional single run name to retain. Other runs remain separate spatial domains. If NULL, import all runs. |
| `...` | Arguments to `Cardinal::readMSIData()`, including `check = TRUE` for binary UUID/checksum validation. With this option, Cardinal reader warnings are treated as errors. |

### Details

Import preserves spectrum representation and metadata without normalization, peak picking, or mandatory alignment. Profile data and unknown centroid status may be imported; `searchAnalyte()` requires known centroided spectra and completed preprocessing. Select a single run before constructing a probability map. For an existing arrays object use `x[Cardinal::run(x) == "sample"]`; for an experiment use `x[, Cardinal::run(x) == "sample", drop = FALSE]`. The supported migration environment is R 4.6 / Bioconductor 3.23 with Cardinal 3.14.0. See the migration documentation for reproducible setup.

### Value

A native `MSImagingArrays` or `MSImagingExperiment` object.

### See Also

[`searchAnalyte`](searchAnalyte.md), `Cardinal::readMSIData`
