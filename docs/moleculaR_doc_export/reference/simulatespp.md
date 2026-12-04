# simulatespp: Simulate a Spatial Point Pattern

Source: `man/simulatespp.Rd` | Package: moleculaR 0.9.7

## Simulate a Spatial Point Pattern

### Description

Simulate background and hotspot Poisson point patterns with empirical intensity marks. This utility is independent of spectral preprocessing.

### Usage

``` R
simulatespp(
  lambdaHotspot,
  lambdaBackground,
  intensityData,
  radius,
  backgroundUpperThr = 0.75,
  hotspotLowerThr = 0.75,
  shape = "centralCircle",
  backgroundLength = 100,
  seed = NULL,
  gtPlot = FALSE,
  sppPlot = TRUE
)
```

### Arguments

|  |  |
|----|----|
| `lambdaHotspot` | Non-negative hotspot point density per unit area. |
| `lambdaBackground` | Non-negative background point density per unit area. |
| `intensityData` | Finite non-negative empirical intensity values. Each quantile pool must contain enough values for sampling without replacement. |
| `radius` | Hotspot radius (or radii); see \[createHotspotWin()\]. |
| `backgroundUpperThr` | Background intensity quantile cutoff in \[0,1\]. |
| `hotspotLowerThr` | Hotspot intensity quantile cutoff in \[0,1\]. |
| `shape` | centralCircle, multiCircle, or donut. |
| `backgroundLength` | Positive square-domain side length. |
| `seed` | Optional random seed for reproducibility. |
| `gtPlot` | Logical; plot ground-truth windows. |
| `sppPlot` | Logical; plot the simulated marked point pattern. |

### Value

An analytePointPattern with background/foreground metadata, usable with spatial utilities or \[probMap()\]. Existing sampling is unchanged.

### Examples

``` R
simulation <- simulatespp(0.1, 0.1, seq_len(10000),
    radius = 2,
    backgroundLength = 20, seed = 4, sppPlot = FALSE
)
```
