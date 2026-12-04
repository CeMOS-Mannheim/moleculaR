# probMap: Calculate molecular probablity maps

Source: `man/probMap.Rd` | Package: moleculaR 0.9.7

## Calculate molecular probablity maps

### Description

This function creates molecular probability maps from a given spatial point pattern representation.

### Usage

``` R
probMap(
  sppMoi,
  reference = NULL,
  bw = 2.25,
  edgeCorrection = FALSE,
  bwMethod = "spAutoCor",
  csrMoi = NULL,
  pvalThreshold = 0.05,
  pvalCorrection = "BH",
  diagPlots = FALSE,
  seed = NULL,
  verbose = TRUE,
  ...
)
```

### Arguments

|  |  |
|----|----|
| `sppMoi` | The analyte spatial point pattern. For an existing ion image matrix or array, first convert it with [`ionImage2spp`](ionImage2spp.md). |
| `reference` | An sppMoi object that is designated as the "control" or "null" alternative of `sppMoi`. If supplied the csrMoi model will be generated from the intensities of this object. |
| `bw` | Gaussian kernel standard deviation in the spatial coordinates' units. Defaults to a fixed 2.25, an empirical starting point for unit-spaced pixel coordinates. A positive numeric scalar uses that fixed bandwidth without selection. Use `"auto"` to request selection with `bwMethod`; `spAutoCor` then uses the historical candidates `seq(0.5, 10)`. A positive numeric vector in increasing order supplies custom candidates. |
| `edgeCorrection` | a logical. Whether to apply edge correction through erosion by calling 'spatstat.geom::erosion'. This could be beneficial for removing edge artifacts which might otherwise impact the result. |
| `bwMethod` | Automatic selection method: `"spAutoCor"` selects the elbow of the Moran's I sensitivity curve; `"scott"` uses the isotropic Scott rule. Explicitly supplying this argument while omitting `bw` requests automatic selection. An explicitly supplied numeric scalar `bw` takes precedence over this argument. |
| `csrMoi` | Pre-computed wighted csrMoi model corresponding to the given sppMoi. This could be useful when generating hotspot-bw curves. For internal use only. |
| `pvalThreshold` | The p-value threshold to be used for the hypothesis testing. |
| `pvalCorrection` | The method used for p-values correction, see '?p.adjust' for more details. |
| `diagPlots` | whether to plot the Gaussian bw selection procedure, ignored when `bwMethod = "scott"`. |
| `seed` | a single value, interpreted as integer or 'NULL' (default) controlling the process of random number generation. If set, ensures that the same CSR model is generated at different runs for the same input 'sppMoi' |
| `verbose` | whether to output progress. |
| `...` | arguments passed to 'plot' for bandwidth plotting when 'bwMethod="spAutoCor"'. |

### Details

Changing the bandwidth changes the density estimates and may change hotspot/coldspot classifications. The fixed default is a practical starting point, not a dataset-specific optimum. With unit-spaced pixel coordinates, 2.25 means 2.25 pixels; different physical pixel sizes imply different physical smoothing scales. Rescaled coordinates require a correspondingly rescaled bandwidth. To recover the previous default selection, use `bw = "auto"` or `bw = seq(0.5, 10)` with `bwMethod = "spAutoCor"`.

### Value

An S3 object of type molProbMap with the following entries\

- bw: fixed or selected Gaussian bandwidth actually used.

- sppMoi: the input point pattern, with optional edge erosion applied.

- csrMoi: calculated complete spatial randomness model for the input sppMoi.

- rhoMoi: density image of the input point pattern sppMoi.

- rhoCsr: density image of the computed csrMoi pattern.

- hotspotpp: the remaining points (type 'ppp') which lie within the hotspot mask as a spatial point pattern.

- hotspotIm: the hotspot image of type 'im'.

- hotspotMask: the hotspot mask of type 'owin'.

- coldspotpp: the remaining points (type 'ppp') which lie within the coldspot mask as a spatial point pattern.

- coldspotIm: the coldspot image of type 'im'.

- coldspotMask: the coldspot mask of type 'owin'.

### Examples

``` R
image <- matrix(1, 16, 16)
image[5:10, 6:11] <- 20
pattern <- ionImage2spp(image)
map <- probMap(pattern, seed = 1, verbose = FALSE) # fixed bw = 2.25
# Explicit automatic selection:
# map <- probMap(pattern, bw = "auto", seed = 1)
# map <- probMap(pattern, bwMethod = "scott", seed = 1)
```
