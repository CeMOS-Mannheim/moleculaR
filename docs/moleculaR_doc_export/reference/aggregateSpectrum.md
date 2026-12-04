# aggregateSpectrum: Aggregate spectra over a region of interest

Source: `man/aggregateSpectrum.Rd` | Package: moleculaR 0.9.7

## Aggregate spectra over a region of interest

### Description

Compute a mean, sum or maximum spectrum from selected acquired pixels of a Cardinal dataset. Individual-axis arrays use a temporary diagnostic bin grid; shared-axis experiments retain their existing features. The result can be passed to [`focusPlot()`](focusPlot.md) or used independently for comparison, export and other spectral workflows.

### Usage

``` R
aggregateSpectrum(
  x,
  method = c("mean", "sum", "max"),
  roi = NULL,
  coordinates = NULL,
  subset = NULL,
  featureChunkSize = NULL,
  verbose = FALSE,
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
| `x` | A Cardinal MSImagingArrays or MSImagingExperiment with completed processing. Both centroided and profile data are supported. Array binning summarizes stored observations; it does not reconstruct a profile signal. |
| `method` | Summary across selected pixels: mean, sum or max. |
| `roi` | Optional spatstat owin. Select acquired pixel centres inside it, respecting holes and disconnected regions. |
| `coordinates` | Optional data.frame, matrix or S4Vectors DataFrame with numeric x and y columns listing exact acquired pixel centres. Repeated or unacquired pairs are errors. Additional columns are ignored. |
| `subset` | Optional logical expression evaluated in Cardinal pixelData(x), with variables in the calling environment also available. Use this for existing region tags, coordinate bounds or run selection. A logical vector must have one non-missing value per pixel; scalar TRUE/FALSE is also allowed. |
| `featureChunkSize` | Optional number of feature rows per block. The default uses the same byte-budget calculation as [`filterPeaks()`](filterPeaks.md) for the selected pixels. Statistics are computed serially through Cardinal/matter. |
| `verbose` | Logical; show feature-block progress. |
| `fwhmObj` | FWHM model for array binning, normally from [`estimateFwhm()`](estimateFwhm.md) or [`useDefaultFwhm()`](useDefaultFwhm.md). Required for arrays unless `binResolution` is supplied. |
| `binsPerFwhm` | Positive number of diagnostic bins per modeled FWHM, default two (half-FWHM spacing). This is a provisional display/aggregation choice. FWHM describes peak width and does not estimate mass accuracy. |
| `binResolution` | Optional positive explicit Cardinal bin resolution, in `binUnits`. If supplied, it overrides model-based resolution. |
| `binUnits` | `"ppm"` (default) or `"mz"` (absolute Da). The model-derived resolution is the smallest predicted FWHM in these units divided by `binsPerFwhm`, evaluated over 1,025 equally spaced masses in `massRange` plus model knots within that range. A uniform ppm grid therefore changes its absolute bin width with mass. Binning controls apply only to arrays. |
| `massRange` | Optional positive increasing pair of masses for the array diagnostic view. Defaults to the range across all selected spectra, not just the first spectrum. Restrict it for focused diagnostics. The grid starts at its lower bound and extends to the first centre at or above its upper bound so an incomplete final step cannot drop the last observations. Matching uses Cardinal's half-bin tolerance, which may include observations just outside the requested range. Results record both requested and actual grid ranges. |

### Details

All supplied selection criteria are intersected. With no criteria, all pixels are selected. An empty selection or selection spanning multiple runs is an error; restrict the run using subset or native Cardinal indexing. As with other spatial utilities, select a single z plane before using this function.

For experiments, shared feature order and duplicate masses are retained. For arrays, select the pixels first and call [`Cardinal::bin()`](https://rdrr.io/bioc/Cardinal/man/bin.html) with `method = "sum"` to create a temporary lazy view. Each bin sums the observed intensities in each selected spectrum before the requested cross-pixel statistic is taken. The mean includes zero signal and divides by the full selected pixel count. No normalization, peak picking or modification of the original data occurs. Selected intensities must be finite and non-negative, and at least one feature must exist. Complete any queued processing with Cardinal::process() beforehand.

Only a bounded feature-by-selected-pixel block is materialized at a time. Memory also includes the output spectrum and pixel-selection metadata; one feature across all selected pixels is the minimum block size. Original data, metadata and backing files are unchanged.

### Value

A list with numeric mz and intensity vectors and a metadata list containing method, nPixels, acquisition-order pixel indices, run, centroided status, and selection criteria. No backing file is required for the returned spectrum. Array results also record `metadata$binning`, including resolution, units, mass range and the model/override source. No bins are added to an already shared-axis input. [`focusPlot()`](focusPlot.md) uses centroided status to choose its default stick or line display.

### See Also

[`focusPlot()`](focusPlot.md), [`readMsi()`](readMsi.md), [`normalizeIntensity()`](normalizeIntensity.md), [`Cardinal::bin()`](https://rdrr.io/bioc/Cardinal/man/bin.html), [`Cardinal::peakAlign()`](https://rdrr.io/bioc/Cardinal/man/peakAlign.html)

### Examples

``` R
x <- Cardinal::MSImagingExperiment(
    spectraData = list(intensity = matrix(c(2, 4, 0, 6, 8, 0), nrow = 2)),
    featureData = Cardinal::MassDataFrame(c(100, 101)),
    pixelData = Cardinal::PositionDataFrame(data.frame(x = 1:3, y = 1)),
    centroided = TRUE
)
Cardinal::pixelData(x)$region <- c("tumour", "tumour", "other")
spectrum <- aggregateSpectrum(x, subset = region == "tumour")
spectrum$intensity
focusPlot(spectrum, m = 100, fwhm = 0.1)
window <- spatstat.geom::owin(c(0.5, 2.5), c(0.5, 1.5))
aggregateSpectrum(x, method = "sum", roi = window)
aggregateSpectrum(x, method = "max", coordinates = data.frame(x = 1, y = 1))
# Non-unified centroided arrays: temporary bins from the fitted FWHM model.
example <- readExampleData()
aggregateSpectrum(example$msData, fwhmObj = example$fwhmObj,
                  massRange = c(788.5, 788.6))
```
