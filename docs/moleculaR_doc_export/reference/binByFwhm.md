# binByFwhm: Bin a Cardinal dataset using modeled FWHM spacing

Source: `man/binByFwhm.Rd` | Package: moleculaR 0.9.7

## Bin a Cardinal dataset using modeled FWHM spacing

### Description

Create a shared mass grid with [`Cardinal::bin()`](https://rdrr.io/bioc/Cardinal/man/bin.html), using a fitted FWHM model to choose its resolution. Both individual-axis arrays and already aligned experiments are binned explicitly.

### Usage

``` R
binByFwhm(
  x,
  fwhmObj = NULL,
  binsPerFwhm = 2,
  binResolution = NULL,
  binUnits = c("ppm", "mz"),
  massRange = NULL,
  method = c("sum", "mean", "max", "min"),
  verbose = FALSE,
  validate = FALSE
)
```

### Arguments

|  |  |
|----|----|
| `x` | A loaded Cardinal MSImagingArrays or MSImagingExperiment with no queued processing. Profile and centroided data are supported. |
| `fwhmObj` | Model from [`estimateFwhm()`](estimateFwhm.md) or [`useDefaultFwhm()`](useDefaultFwhm.md). Required unless `binResolution` is supplied. |
| `binsPerFwhm` | Positive number of bins per modeled FWHM; default two. |
| `binResolution` | Optional positive resolution in `binUnits`, overriding the FWHM model. |
| `binUnits` | Grid units: `"ppm"` (default) or `"mz"` (absolute Da). |
| `massRange` | Optional pair of positive masses in increasing order. Defaults to the range of all observed masses. Equal bounds are supported. |
| `method` | Within-spectrum aggregation passed to Cardinal: sum (default), mean, max or min. |
| `verbose` | Logical; show Cardinal binning messages. |
| `validate` | Logical; default FALSE. If TRUE, read and validate all original spectra before binning: masses must be positive and finite, and intensities must be finite, non-negative and match the mass-vector lengths. This optional moleculaR policy adds a full read of the input spectra. |

### Details

The resolution is the smallest predicted FWHM in the chosen units divided by `binsPerFwhm`, evaluated at 1,025 equally spaced probe masses plus available model knots in the requested range. This is a single scalar resolution, not a locally adaptive grid. The default half-FWHM spacing is provisional, not an established optimum or an estimate of mass accuracy. Use `binsPerFwhm = 4` for quarter-FWHM spacing.

The first centre is the lower range bound; the last is the first centre at or above the upper bound. Native half-bin matching can include observations just outside the requested range. For sum binning its tolerance is half the spacing (one quarter of the narrowest modeled FWHM with the default). Binning can combine observations and change downstream extraction results. It does not reconstruct profile signals or recalibrate measured masses.

By default, no intensity values are read by the wrapper. With an explicit `massRange`, no mass values are read by the wrapper either. Without it, only masses are read to determine the range across all spectra (the shared mass axis of an experiment is read once). Cardinal handles construction and subsequent access to the binned view. Use `validate = TRUE` to request the additional original-spectrum checks, one spectrum at a time. The returned intensity storage is a lazy Cardinal/matter view; no full intensity matrix is materialized or source file overwritten. Use native Cardinal subsetting before calling to restrict pixels or runs. Execute any queued preprocessing explicitly with Cardinal::process() beforehand.

### Value

A Cardinal MSImagingExperiment on the new shared mass grid, retaining pixel order and pixel metadata. `S4Vectors::metadata(result)$moleculaRBinning` records resolution, units, bins per FWHM, requested and actual grid ranges, aggregation method, probe count and resolution source.

### See Also

[`aggregateSpectrum()`](aggregateSpectrum.md), [`Cardinal::bin()`](https://rdrr.io/bioc/Cardinal/man/bin.html)

### Examples

``` R
x <- Cardinal::MSImagingExperiment(
    spectraData = list(intensity = matrix(c(2, 4, 3, 5), nrow = 2)),
    featureData = Cardinal::MassDataFrame(c(100, 100.02)),
    pixelData = Cardinal::PositionDataFrame(data.frame(x = 1:2, y = 1)),
    centroided = TRUE
)
model <- fwhm(function(mz) rep(0.1, length(mz)))
binned <- binByFwhm(x, model, binUnits = "mz")
Cardinal::mz(binned)
S4Vectors::metadata(binned)$moleculaRBinning
```
