# createSpatialWindow: Create Spatial Window of MSI Data

Source: `man/createSpatialWindow.Rd` | Package: moleculaR 0.9.7

## Create Spatial Window of MSI Data

### Description

This function creates 'spatstat.geom::owin' polygonal spatial window which represents the boundaries of the tissue under study.

### Usage

``` R
createSpatialWindow(
  pixelCoords,
  isPolygon = FALSE,
  clean = FALSE,
  plot = TRUE,
  pixelSize = NULL
)
```

### Arguments

|  |  |
|----|----|
| `pixelCoords` | a data frame with x and y columns containing the coordinates of all pixels within a given MSI data. A 'matrix' will be coerced into a data frame. |
| `isPolygon` | a logical, whether 'pixelCoords' represents the coordinates of a polygon or not. |
| `clean` | logical, whether to fill holes created by missing pixels. |
| `plot` | whether to plot. |
| `pixelSize` | Optional positive pixel width (one number for square pixels, or x and y widths). For pixel coordinates, fixes the grid spacing instead of inferring it from observed positions. Supports single rows or columns and gaps between observed pixels. Ignored when `isPolygon = TRUE`. |

### Value

A spatial window object of type 'spatstat.geom::owin'.
