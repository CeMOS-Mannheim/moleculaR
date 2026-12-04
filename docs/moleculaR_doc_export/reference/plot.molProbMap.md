# plot.molProbMap: Plot molecular Probability Maps

Source: `man/plot.molProbMap.Rd` | Package: moleculaR 0.9.7

## Plot molecular Probability Maps

### Description

A method to plot MPMs with different combinations.

### Usage

``` R
## S3 method for class 'molProbMap'
plot(
  x,
  what = "detailed",
  densityAsBase = FALSE,
  sppArgs = list(),
  imageArgs = list(),
  fArgs = list(),
  rescale = TRUE,
  smooth = FALSE,
  zero.rm = FALSE,
  signifArea = "both",
  ionImage = NA,
  figLegend = TRUE,
  lwd.signifArea = 5,
  col.hotspot = "red",
  col.coldspot = "blue",
  ...
)
```

### Arguments

|  |  |
|----|----|
| `x` | S3 object of type 'molProbMap'. |
| `what` | What to plot, c("detailed", "analytePointPattern", "csrPointPattern", "analyteDensityImage", "csrDensityImage", "kdeIntensitiesDistr", "MPM"). The "detailed" option plots all options. |
| `densityAsBase` | a logical, if set to 'TRUE', the base image, ontop of which hotspot/coldspot contours are plotted, is taken from the estimated density image of m/z MOI. Otherwise (default), the Gaussian-weighted ion image is used. |
| `sppArgs` | A named list of arguments passed to `plotAnalyte` for "analytePointPattern" and "csrPointPattern". The default palette is viridis; use `list(colourPal = "inferno")` for the previous palette. |
| `imageArgs` | A named list of arguments passed to `plotImg` for "analyteDensityImage", "csrDensityImage" and "MPM". The default palette is viridis; use `list(colourPal = "inferno")` for the previous palette. |
| `fArgs` | a named list of arguments to be passed to 'base::plot' for plotting "kdeIntensitiesDistr". There are sensible defaults. |
| `rescale` | logical, whether to scale the intensities of the output plot to the existing (0,10\] display interval. |
| `smooth` | logical, whether to apply image smoothing via an isotropic Gaussian kernel. |
| `zero.rm` | logical, whether to remove zero-valued pixels from the intensity image. |
| `signifArea` | a character indicating which significance area to plot i.e. c("both", "hotspot", "coldspot"). |
| `ionImage` | an optional rastered image of type 'im' of the corresponding "regular" ion image, used for comparison. Could be generated via 'moleculaR::searchAnalyte(..., wMethod = "sum")' and subsequently using 'pixellate'. |
| `figLegend` | Whether to show the `Hotspot` and `Coldspot` contour legend. It is centered in the bottom margin, with its top 0.25 inches below the plot region. Leave enough bottom margin when customizing `par`. |
| `lwd.signifArea` | numeric, the width of the hotspot and coldspot contours. |
| `col.hotspot` | Color of the dashed hotspot contour and its legend entry (default red). A wider white underlay separates the contour from the image. |
| `col.coldspot` | Color of the dashed coldspot contour and its legend entry (default blue). A wider white underlay separates the contour from the image. |
| `...` | Additional image plotting arguments, merged with imageArgs. |

### Value

nothing, plots only.
