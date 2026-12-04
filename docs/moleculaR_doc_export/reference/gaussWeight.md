# gaussWeight: Gaussian weight as a function of distance and fwhm

Source: `man/gaussWeight.Rd` | Package: moleculaR 0.9.7

## Gaussian weight as a function of distance and fwhm

### Description

This function is used to estimate the appropriate Gaussian weighting to scale the intensities to be used with the lipid search method. The Gaussian is constructed based on fwhm(m).

### Usage

``` R
gaussWeight(
  x,
  m,
  fwhm,
  ionMode = NA,
  plot = FALSE,
  savePlot = FALSE,
  path = file.path(getwd(), paste0("lipidSearch-", m, ".svg"))
)
```

### Arguments

|  |  |
|----|----|
| `x` | Numeric measured masses in Da at which to evaluate the Gaussian. |
| `m` | a numeric, the theoretical mass. |
| `fwhm` | a numeric, the estimated fwhm as a function of m/z, see '?estimateFwhm'. |
| `ionMode` | Optional negative/positive ionization indicators used for plot ticks. |
| `plot` | whether to plot. |
| `savePlot` | whether to save a plot as svg. |
| `path` | path to the saved plot. |

### Value

Returns a numeric vector of the same length as x, representing the corresponding weights.
