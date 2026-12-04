# .bw.spAutoCorr: Calculate Gaussian bandwidth based on spatial autocorrelation - `spAutoCor`

Source: `man/dot-bw.spAutoCorr.Rd` | Package: moleculaR 0.9.7

## Calculate Gaussian bandwidth based on spatial autocorrelation - 'spAutoCor'

### Description

This function computes the Gaussian bandwidth based on sensitivity analysis of spatial autocorrlation. This is used internally in 'moleculaR::probMap'.

### Usage

``` R
.bw.spAutoCorr(
  sppMoi,
  bw = c(0.5, seq(1, 9, 1)),
  plot = FALSE,
  verbose = FALSE,
  ...
)
```

### Arguments

|  |  |
|----|----|
| `sppMoi` | The spatial point pattern, object of type 'ppp'. |
| `bw` | bandwidth steps at which to compute density and the corresponding Moran's I statistic. |
| `plot` | whether to plot the result. |
| `verbose` | whether to output progress. |
| `...` | arguments passed to 'plot' for bandwidth plotting. |

### Value

A numeric, the estimated Gaussian bandwidth.
