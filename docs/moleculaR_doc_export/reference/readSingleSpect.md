# readSingleSpect: Read a single spectrum

Source: `man/readSingleSpect.Rd` | Package: moleculaR 0.9.7

## Read a single spectrum

### Description

Read a single spectrum from a TSV with m/z and intensity columns. By default, the first row is treated as a header.

### Usage

``` R
readSingleSpect(path, header = TRUE)
```

### Arguments

|  |  |
|----|----|
| `path` | Character string, path to the two-column TSV file. |
| `header` | Logical; whether the first row is a header (default TRUE, preserving the historical reader). Use FALSE for headerless numeric files. |

### Value

A numeric `moleculaRSpectrum` list with `mz` and `intensity` vectors, accepted directly by `estimateFwhm()`. Masses must be positive and strictly increasing; intensities must be finite and non-negative.
