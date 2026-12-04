# superimposeNoise: Add simulated spectral noise to MSI data

Source: `man/superimposeNoise.Rd` | Package: moleculaR 0.9.7

## Add simulated spectral noise to MSI data

### Description

Public simulation utility supporting both Cardinal MSI representations. Reference signals are per-pixel sums in inclusive FWHM windows. Noise is added at exact theoretical masses; interference uses an explicit offset.

### Usage

``` R
superimposeNoise(
  x = NULL,
  spData = NULL,
  method,
  mz,
  fwhm,
  noiseFactor = 1,
  searchFactor = 3,
  sigmainterference = 2,
  mzTrim = 0,
  numSpikedPeaks = 10,
  returnMat = FALSE,
  verbose = FALSE,
  seed = NULL,
  outfile = NULL
)
```

### Arguments

|  |  |
|----|----|
| `x` | A known-centroided Cardinal MSI object with completed processing. |
| `spData` | Alternative name for x. Supply exactly one of these arguments. |
| `method` | Gaussian, Poisson, intensityArtifacts, or interference. |
| `mz` | Positive target masses, without duplicates. |
| `fwhm` | Positive FWHM values paired with mz. |
| `noiseFactor` | Non-negative multiplier for Gaussian SD or Poisson mean. |
| `searchFactor` | Positive number of Gaussian SDs for reference extraction. |
| `sigmainterference` | Non-negative offset in Gaussian SDs, no larger than searchFactor, used only for interference. |
| `mzTrim` | Non-negative half-width for trimming a single target; zero retains the full spectra. Multiple targets require zero. |
| `numSpikedPeaks` | Number of distinct acquired pixels receiving artifacts. |
| `returnMat` | Logical; TRUE explicitly exports an aligned sparse matrix. This requires aligned input and no inserted mass rows or trimming. |
| `verbose` | Logical; show reference-extraction progress. |
| `seed` | Optional non-negative integer random seed. |
| `outfile` | Optional new backing-file prefix; see \[shrinkData()\]. |

### Details

Gaussian noise is abs(rnorm(n, mean(signal), sd(signal)\*noiseFactor)); one pixel has SD zero. Poisson uses mean(signal)\*noiseFactor. Artifacts sample the established 101-point grid from maximum signal to five times that maximum. Interference uses Gaussian noise at mz plus the specified offset. Set.seed or seed makes random draws reproducible. Different runs must be selected explicitly before estimating a shared reference. All-zero queries fail explicitly. Memory includes extracted target signals and sampled noise, and grows with pixel and target counts.

### Value

File-backed MSImagingArrays, retaining pixel/run/experiment metadata. With returnMat=TRUE, a \[sparseIntensityMatrix()\]. No source is overwritten.

### See Also

\[simulatespp()\], \[focusPlot()\], \[normalizeIntensity()\]
