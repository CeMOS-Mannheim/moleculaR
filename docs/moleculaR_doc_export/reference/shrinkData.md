# shrinkData: Retain selected mass windows in an MSI experiment

Source: `man/shrinkData.Rd` | Package: moleculaR 0.9.7

## Retain selected mass windows in an MSI experiment

### Description

Keep all measured observations inside FWHM-dependent windows without aligning spectra. This utility also works outside probability mapping.

### Usage

``` R
shrinkData(x, mzKeep, fwhmObj, searchFactor = 3, outfile = NULL)

.shrinkData(x, mzKeep, fwhmObj, searchFactor = 3, outfile = NULL)
```

### Arguments

|  |  |
|----|----|
| `x` | A centroided Cardinal MSI object with completed processing. |
| `mzKeep` | Positive target masses; an empty vector retains no features. |
| `fwhmObj` | A fitted or approximate \[fwhm()\] model. |
| `searchFactor` | Number of Gaussian standard deviations on either side. |
| `outfile` | Optional new backing-file prefix. Two files, with suffixes .mz.bin and .intensity.bin, must persist while the result is in use. |

### Value

File-backed MSImagingArrays preserving all acquired pixels and their metadata. Boundaries are inclusive; no nearest-peak rounding occurs.

### See Also

\[normalizeIntensity()\], \[filterPeaks()\], \[superimposeNoise()\]
