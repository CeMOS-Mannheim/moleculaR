# plotAnalyte: Plot analytePointPattern

Source: `man/plotAnalyte.Rd` | Package: moleculaR 0.9.7

## Plot analytePointPattern

### Description

A method to plot 'analytePointPattern' objects. This calls 'plot.ppp' with pre-defined defaults. For more control over the plotting please use 'plot.ppp'.

### Usage

``` R
plotAnalyte(
  obj,
  colourPal = "viridis",
  uniformCol = NULL,
  transpFactor = 1,
  rescale = TRUE,
  pch = 19,
  size = 0.4,
  main = NULL,
  leg.side = "right",
  leg.args = list(cex = 3, cex.axis = 1.25),
  ...
)
```

### Arguments

|  |  |
|----|----|
| `obj` | S3 object of type 'analytePointPattern' (and 'spp'). |
| `colourPal` | Palette name passed to `viridis::viridis_pal`. Defaults to `"viridis"`; use `"inferno"` for the previous palette. |
| `uniformCol` | a character specifying a single colour. This will override 'colourPal'. |
| `transpFactor` | Transparency fraction. Numerical value or vector of values between 0 and 1, giving the opaqueness of a colour. A fully opaque colour has 'transpFactor=1'. |
| `rescale` | logical, whether to scale the intensities of the output plot to the existing (0,10\] display interval. |
| `pch` | a positive integer, or a single character. See '?par'. |
| `size` | the size of the symbol: a positive number or zero. see'?symbolmap'. |
| `main` | character, title of the plot. If not given, the m/z value of 'obj' is used. |
| `leg.side` | position of legend relative to main plot. |
| `leg.args` | list of additional arguments passed to control the legend. see '?spatstat.geom::plot.ppp' for more details. |
| `...` | further arguments passed to 'spatstat.geom::plot.ppp'. |

### Value

nothing, plots only.
