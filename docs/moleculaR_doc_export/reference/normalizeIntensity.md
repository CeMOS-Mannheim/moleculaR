# normalizeIntensity: Normalize Intensity

Source: `man/normalizeIntensity.Rd` | Package: moleculaR 0.9.7

## Normalize Intensity

### Description

This normalizes spectral intensities based on a number of different methods.

### Usage

``` R
normalizeIntensity(
  x,
  method,
  meanMethod = "mean",
  mz = NULL,
  tol = NULL,
  scale = NA_real_,
  zeroAsMissing = TRUE,
  outfile = NULL,
  featureChunkSize = NULL,
  BPPARAM = NULL,
  verbose = FALSE
)
```

### Arguments

|  |  |
|----|----|
| `x` | A native Cardinal MSImagingArrays or MSImagingExperiment object. |
| `method` | The normalization method, one of c('medianFoldChange', 'RMS', 'TIC', 'median', 'IS'). |
| `meanMethod` | Reference aggregation for medianFoldChange: mean, median or sum. |
| `mz` | A numeric, the m/z value of the internal standard (IS) - only relevant for `method='IS'`. |
| `tol` | A numeric, the absolute tolerance for m/z (in Da) - only relevant for `method='IS'`. |
| `scale` | Native input only: positive output scale, or NA for Cardinal's defaults (maximum spectrum length/shared feature count for TIC/RMS, one otherwise). Use one for division-only normalization. |
| `zeroAsMissing` | Native medianFoldChange only: interpret shared zeros as absent centroid peaks (TRUE), or explicitly observed zeros (FALSE). |
| `outfile` | Native input only: new intensity backing file. Defaults to temporary session storage. Keep this file and the original m/z source files accessible, or provide a persistent destination. Existing paths are refused. |
| `featureChunkSize` | Optional feature rows per reference block for native medianFoldChange. The default targets Cardinal's byte budget, or 16 MiB. |
| `BPPARAM` | Optional native BiocParallel backend; serial by default. |
| `verbose` | Logical; show native processing progress. |

### Details

Native TIC and RMS use Cardinal/matter rescaling. Empty/all-zero spectra remain zero. Non-finite inputs and undefined nonzero-spectrum factors raise errors. Default TIC/RMS scales differ from legacy values.

IS first matches the nearest mass within the absolute `tol` on each sorted mass axis and computes all pixel divisors. For a nonzero spectrum whose IS is absent or zero, borrow the divisor from the spatially nearest pixel with an originally observed positive IS in the same run. Distance is Euclidean in the supplied x/y coordinate units; equal-distance ties keep the earliest input pixel. Imputed values never serve as donors. If an affected run has no valid donor, stop before creating an output file. Divide each spectrum by its completed divisor (`⁠IS intensity / scale⁠`); do not zero the spectrum. This replaces the earlier native zero-fill policy. No median fill is used.

For IS, pixelData records `moleculaRISRawFactor`, `moleculaRISFactorImputed` and `moleculaRISSourcePixel`, alongside the applied `moleculaRNormalizationFactor`. Source indices refer to input acquisition order, not a pixel name. Valid donors refer to themselves. Empty/zero spectra have applied divisor one and source NA because no division is needed. Factors are recorded in pixelData and completed processing in Cardinal history. Existing queued preprocessing must be processed explicitly before this call.

Native medianFoldChange requires aligned centroided MSImagingExperiment data. Reference-zero features are excluded from ratios; zeroAsMissing controls the interpretation of other zeros. Arrays are never aligned implicitly.

### Value

Native input returns the same Cardinal class with completed, file-backed intensities in a new backing file.

### References

1.  Veselkov, Kirill, et al. "BASIS: High-performance bioinformatics platform for processing of large-scale mass spectrometry imaging data in chemically augmented histology." Scientific reports 8.1 (2018): 1-11.

2.  Deininger, SC6ren-Oliver, et al. "Normalization in MALDI-TOF imaging datasets of proteins: practical considerations." Analytical and bioanalytical chemistry 401.1 (2011): 167-181.
