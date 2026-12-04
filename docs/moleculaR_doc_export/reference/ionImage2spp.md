# ionImage2spp: Convert an ion image matrix or array to an analyte point pattern

Source: `man/ionImage2spp.Rd` | Package: moleculaR 0.9.7

## Convert an ion image matrix or array to an analyte point pattern

### Description

Convert a plain numeric intensity matrix from any image provider to the spatial representation accepted by [`probMap()`](probMap.md). Three-dimensional arrays, including output from `MALDIquant::msiSlices()`, are also supported.

### Usage

``` R
ionImage2spp(
  x,
  mzVal = NULL,
  slice = NULL,
  orientation = c("xy", "yx"),
  win = NULL,
  zero.rm = TRUE
)
```

### Arguments

|  |  |
|----|----|
| `x` | A numeric matrix or a three-dimensional numeric array. Missing pixels outside the tissue must be `NA` (or `NaN`). |
| `mzVal` | A single m/z value or descriptive label. If `NULL`, use the selected entry of the array's `center` attribute (as supplied by `MALDIquant::msiSlices()`), or the label `"image"` if absent. |
| `slice` | Index along the third dimension. Required for arrays with multiple layers; a singleton third dimension is selected automatically. Leave `NULL` for a plain matrix. The third dimension represents mass layers, not spatial z coordinates. |
| `orientation` | Dimension convention: `"xy"` (default) maps the first dimension to x and the second to y, matching `MALDIquant::msiSlices()`. Use `"yx"` for matrices whose rows represent y and columns represent x. |
| `win` | Optional tissue window of class `spatstat.geom::owin`. It must contain all non-missing pixel centres. Converted to a polygonal window. If `NULL`, build a window from all non-missing pixels with [`createSpatialWindow()`](createSpatialWindow.md), preserving holes and disconnected regions. |
| `zero.rm` | Logical; omit zero-intensity points (default `TRUE`), matching [`searchAnalyte()`](searchAnalyte.md). Zero-valued pixels still contribute to the tissue window. |

### Details

For a plain matrix, no mass metadata or spectrum input is required. `mzVal` is optional and defaults to the descriptive label `"image"` when there is no `center` attribute. Use `orientation = "yx"` for a conventional matrix with rows representing y and columns representing x; the default `"xy"` instead treats rows as x and columns as y.

Coordinates are one-based array indices with unit pixel spacing. Dimension names are not interpreted as coordinates. No transpose, vertical flip, normalization, smoothing, or FWHM-dependent mass weighting is applied. The resulting MPM uses the input image's existing intensities and mass-window aggregation, which may differ from [`searchAnalyte()`](searchAnalyte.md)'s Gaussian weighting.

Only the selected layer is converted. All non-missing intensities in that layer must be finite and non-negative, with at least one positive value. An all-missing or entirely zero image raises an error. A window inferred from an image is appropriate only when its missing pixels describe the tissue boundary. Supply a common `win` when tissue boundaries are known separately or several images should share the same analysis domain.

### Value

An `analytePointPattern` (also a `spatstat` `ppp`) containing original intensities, pixel coordinates, a polygonal window, and m/z metadata.

### See Also

[`im2spp()`](im2spp.md) for `spatstat` images, [`probMap()`](probMap.md), [`createSpatialWindow()`](createSpatialWindow.md).

### Examples

``` R
# A plain matrix: rows = y, columns = x.
image <- matrix(NA_real_, nrow = 20, ncol = 15)
image[3:18, 3:13] <- 1
image[7:13, 6:10] <- 10
spp <- ionImage2spp(image, orientation = "yx")
mpm <- probMap(spp, bw = 1, seed = 1, verbose = FALSE)

# Optionally attach an m/z value or descriptive label.
spp <- ionImage2spp(image, orientation = "yx", mzVal = 788.5447)

# Arrays are also supported; choose a layer when there is more than one.
layers <- array(rep(image, 2), dim = c(20, 15, 2))
attr(layers, "center") <- c(788.5447, 810.6)
spp <- ionImage2spp(layers, orientation = "yx", slice = 2)
# MALDIquant::msiSlices() uses [x, y, mass]: keep orientation = "xy" for it.
```
