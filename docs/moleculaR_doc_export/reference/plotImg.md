# plotImg: Plot raster images of type `im`

Source: `man/plotImg.Rd` | Package: moleculaR 0.9.7

## Plot raster images of type 'im'

### Description

A method to plot 'im' objects of the 'spatstat' package. This calls 'plot.im' with pre-defined defaults. For more control over the plotting please use 'plot.im'.

### Usage

``` R
plotImg(
  obj,
  colourPal = "viridis",
  uniformCol = NULL,
  rescale = TRUE,
  smooth = FALSE,
  transpFactor = 1,
  irange = NULL,
  ribargs = list(las = 2, cex.axis = 1.25),
  ribsep = 0.05,
  ...
)
```

### Arguments

|  |  |
|----|----|
| `obj` | S3 object of type 'im'. |
| `colourPal` | Palette name passed to `viridis::viridis_pal`. Defaults to `"viridis"`; use `"inferno"` for the previous palette. |
| `uniformCol` | a character specifying a single colour. This will override 'colourPal'. |
| `rescale` | logical, whether to scale the intensities of the output plot to the existing (0,10\] display interval. |
| `smooth` | logical, whether to apply image smoothing via an isotropic Gaussian kernel. |
| `transpFactor` | Transparency fraction. Numerical value or vector of values between 0 and 1, giving the opaqueness of a colour. A fully opaque colour has 'transpFactor=1'. |
| `irange` | a numeric of length 2, a custome intensity range for plotting. Incompatible with 'rescale'; if provided, 'rescale' will be set to 'FALSE'. |
| `ribargs` | a list of additional arguments to control the display of the ribbon. see '?spatstat.geom::plot.im' for details. |
| `ribsep` | a numeric controlling the space between the ribbon and the image. |
| `...` | further arguments passed to 'plot.im'. Image titles are drawn in the top plot margin so they remain outside the tissue when the MSI y axis is reversed. Title styling arguments are retained. |

### Value

Invisibly, the colour map returned by 'spatstat.geom::plot.im'. The image is drawn unless 'do.plot = FALSE' is supplied through '...'.
