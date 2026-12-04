# focusPlot: Plot a spectrum around target masses

Source: `man/focusPlot.Rd` | Package: moleculaR 0.9.7

## Plot a spectrum around target masses

### Description

Display one Cardinal spectrum and its FWHM-based Gaussian search windows. Numeric mz/intensity lists, including [`readSingleSpect()`](readSingleSpect.md) and [`aggregateSpectrum()`](aggregateSpectrum.md) output, also work. Optionally aggregate an ROI directly.

### Usage

``` R
focusPlot(
  x,
  m,
  fwhm = NULL,
  sigmalim = 6,
  col = NULL,
  pixel = 1L,
  type = NULL,
  ...,
  roi = NULL,
  coordinates = NULL,
  subset = NULL,
  method = c("mean", "sum", "max"),
  featureChunkSize = NULL,
  fwhmObj = NULL,
  binsPerFwhm = 2,
  binResolution = NULL,
  binUnits = c("ppm", "mz"),
  massRange = NULL
)
```

### Arguments

|  |  |
|----|----|
| `x` | A Cardinal MSI object or numeric mz/intensity list/data frame. |
| `m` | Positive target mass vector. |
| `fwhm` | Positive widths paired with m, usually from [`getFwhm()`](getFwhm.md). If NULL, derive them from `fwhmObj`. Supply either widths or a model. |
| `sigmalim` | Positive number of standard deviations defining the focus. Gaussian overlays span three standard deviations on either side. |
| `col` | Optional colors paired with the target masses. |
| `pixel` | Spectrum index in acquisition order. Defaults to the first. |
| `type` | Optional base graphics type; default h for centroided Cardinal spectra (including aggregates with centroid metadata) and l otherwise. |
| `...` | Additional arguments to graphics::plot(), such as main or lwd. |
| `roi`, `coordinates`, `subset` | Optional [`aggregateSpectrum()`](aggregateSpectrum.md) pixel restrictions. Supplying a restriction requests aggregation of the selected spectra. These arguments are named-only and cannot be combined with pixel. |
| `method` | Optional aggregation method: mean, sum or max. Explicitly supplying method requests aggregation even without a pixel restriction. |
| `featureChunkSize` | Optional feature rows per aggregate block; see [`aggregateSpectrum()`](aggregateSpectrum.md). These options leave single-pixel plotting unchanged. |
| `fwhmObj` | Optional FWHM model, also used to choose array diagnostic bin resolution. If only target widths are given, array aggregation uses a local linear interpolation of those widths (constant beyond the supplied targets). |
| `binsPerFwhm`, `binResolution`, `binUnits`, `massRange` | Array binning controls passed to [`aggregateSpectrum()`](aggregateSpectrum.md). Defaults are two bins per FWHM, with model-derived ppm resolution. The default array `massRange` is the displayed Gaussian focus range, avoiding a full-acquisition bin grid for a zoomed plot. Supplying these controls explicitly requests aggregation; supplying only a model does not. |

### Details

With no aggregation options, plot the spectrum selected by pixel, retaining support for both Cardinal MSI representations. Supply roi, coordinates or subset to plot a mean spectrum over the matching pixels. Selection criteria are intersected. Use subset for Cardinal pixelData tags, such as `subset = region == "tumour"`, or coordinate bounds.

Explicit `method = "mean"`, `"sum"` or `"max"` also requests aggregation, using all pixels when no restriction is supplied. MSImagingArrays are binned temporarily using the FWHM model or supplied target widths; shared-axis experiments retain their features. Do not combine pixel with aggregation options. Empty selections, multiple selected runs and queued processing follow the errors documented in [`aggregateSpectrum()`](aggregateSpectrum.md).

To reuse or inspect the summary, call [`aggregateSpectrum()`](aggregateSpectrum.md) first and pass its mz/intensity output to this function. Direct ROI plotting delegates to that same utility; it applies the same statistics, validation and zero-signal policy. Both workflows retain aggregation metadata in the returned plot data. An explicit type always overrides the default inferred from centroid status.

### Value

Invisibly, the plotted numeric spectrum and sorted target/width/color table. Aggregate metadata are included when present. Without aggregation, only one spectrum is retrieved. The original object is not changed.

### See Also

[`aggregateSpectrum()`](aggregateSpectrum.md) for selection, statistics and returned metadata; [`readSingleSpect()`](readSingleSpect.md) for individual numeric profiles.

### Examples

``` R
example <- readExampleData()
focusPlot(example$msData, 788.5447, getFwhm(example$fwhmObj, 788.5447))
# Aggregate the original arrays using temporary FWHM-based diagnostic bins.
focusPlot(example$msData, 788.5447, fwhmObj = example$fwhmObj, method = "mean")

# A shared-axis experiment with reusable Cardinal region tags.
x <- Cardinal::MSImagingExperiment(
    spectraData = list(intensity = matrix(c(2, 4, 0, 6, 8, 0), nrow = 2)),
    featureData = Cardinal::MassDataFrame(c(100, 101)),
    pixelData = Cardinal::PositionDataFrame(data.frame(x = 1:3, y = 1)),
    centroided = TRUE
)
Cardinal::pixelData(x)$region <- c("tumour", "tumour", "other")
# Two-step workflow: retain the spectrum for other analyses.
spectrum <- aggregateSpectrum(x, subset = region == "tumour", method = "mean")
focusPlot(spectrum, m = 100, fwhm = 0.1)
# The same mean spectrum can be plotted directly.
focusPlot(x, m = 100, fwhm = 0.1, subset = region == "tumour")
# Coordinate bounds and another aggregation method.
focusPlot(x, m = 100, fwhm = 0.1, subset = x <= 2, method = "max")
```
