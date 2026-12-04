# estimateFwhm: Estimation of fwhm as a function of m/z axis

Source: `man/estimateFwhm.Rd` | Package: moleculaR 0.9.7

## Estimation of fwhm as a function of m/z axis

### Description

Estimate FWHM as a function of m/z from spectra, or use an approximate instrument model when spectra are unavailable.

### Usage

``` R
estimateFwhm(
  s = NULL,
  spectraSampling = 10,
  peakSampling = 1000,
  numCores = 1,
  smoothingMethod = "loess",
  SNR = 5,
  plot = FALSE,
  savePlot = NULL,
  modality = "FTICR",
  userMassRes = NULL,
  constant = FALSE,
  mz = NULL,
  intensity = NULL,
  peakIndices = NULL,
  peakMethod = "diff",
  BPPARAM = NULL
)
```

### Arguments

|  |  |
|----|----|
| `s` | A numeric profile returned by [`readSingleSpect()`](readSingleSpect.md), a list/data frame with mz/intensity vectors, a list of those profiles, a native Cardinal object with known profile status, or an mz/fwhm table of precomputed widths (optional snr column). A numeric m/z vector can be paired with intensity. supply NULL to use [`useDefaultFwhm()`](useDefaultFwhm.md). |
| `spectraSampling` | an integer specifying how many spectra should be used for fwhm estimation (the lower the faster) for a list or Cardinal experiment. Defaults to 10. |
| `peakSampling` | an integer specifying how many detected peaks (in each spectrum) to consider for fwhm estimation, the lower the faster. Defaults to 1000. |
| `numCores` | Positive worker count for native Cardinal processing. The default is serial; values above one use Snow workers. |
| `smoothingMethod` | a character, one of `c('loess','superSmoother')`, the method that is used for fitting a smoothing curve to represent fwhm as a function of m/z. Defaults to `loess` which produced better fits but takes longer to compute. |
| `SNR` | an optional numeric, the minimum SNR level of the peaks that are used for fwhm estimation. |
| `plot` | whether to plot the result. |
| `savePlot` | either `NULL` or file path to save a plot as svg. |
| `modality` | Instrument type used only when `s` is `NULL`: `"FTICR"` (default), `"TOF-reflector"`, or `"TIMS-TOF"`. Aliases `"TOF"` and `"timsTOF"` are accepted. |
| `userMassRes` | Optional resolving power and reference m/z, supplied as `c(massRes = 150000, mass = 400)`. Used only when `s` is `NULL`. |
| `constant` | Logical; use a constant width instead of the instrument model when `s` is `NULL`. Passed to [`useDefaultFwhm()`](useDefaultFwhm.md). |
| `mz` | Optional numeric mass vector paired with intensity, instead of s. |
| `intensity` | Numeric profile intensities paired with numeric s or mz. |
| `peakIndices` | Optional unique sample indices for one numeric profile. Supplying these isolates peak-width calculations from automatic picking. |
| `peakMethod` | Native Cardinal peakPick method; default diff. Other supported methods are sd, mad, quantile, filter and cwt. |
| `BPPARAM` | Optional native BiocParallel backend; keep numCores at one when supplying it. Caller-started backends retain their lifecycle. |

### Details

When `s` is omitted or `NULL`, [`useDefaultFwhm()`](useDefaultFwhm.md) supplies an approximate model and a message reports the instrument and resolving power assumed. Defaults are 123000 (FTICR), 10000 (TOF-reflector), and 40000 (TIMS-TOF), all at m/z 249. FTICR scales the bundled nonlinear curve; TOF models use constant resolving power. Measured widths are preferable when available. Invalid spectra or failed estimation raise errors rather than using a default. Sampling, smoothing and SNR settings apply only to supplied spectra.

Native automatic picking uses Cardinal, which can select different peaks from the historical MALDIquant SuperSmoother detector. The half-height linear interpolation and the loess/SuperSmoother curve-fitting choices are preserved. Sampling uses R's random stream; set.seed() makes selected spectra and peaks reproducible. Only selected Cardinal profiles are retrieved. Profile masses must be strictly increasing; select one run and complete queued processing explicitly before fitting a Cardinal experiment. Known centroided or unknown-status Cardinal input cannot supply measured widths directly. Use a native mz/fwhm table when widths were measured elsewhere. Invalid/unbounded calculated widths are discarded with a warning and recorded; at least five distinct valid width samples are required for native fitting.

### Value

An S3 `fwhm` object containing `fwhmInterpolator`, `peaks`, and `fwhmVals`. For default models, widths are model predictions rather than measurements. Native measured models also contain estimation metadata recording sampled spectra, peak selection, detected/discarded counts and processing settings.

### Examples

``` R
fticr <- estimateFwhm()
timstof <- estimateFwhm(modality = "TIMS-TOF")
custom <- estimateFwhm(userMassRes = c(massRes = 150000, mass = 400))
getFwhm(custom, 400)
# With measured data: estimateFwhm(s = spectra)
```
