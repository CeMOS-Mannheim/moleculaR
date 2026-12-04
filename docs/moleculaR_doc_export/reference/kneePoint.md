# kneePoint: Find Knee (or elbow) point of a curve

Source: `man/kneePoint.Rd` | Package: moleculaR 0.9.7

## Find Knee (or elbow) point of a curve

### Description

This function calculates the knee/elbow point of a curve based on the kneedle algorithm (Satopaa et al., 2011). This simplified implementation is used by [`.bw.spAutoCorr`](dot-bw.spAutoCorr.md) and can also analyze other numeric curves.

### Usage

``` R
kneePoint(
  x,
  y,
  df = 7,
  xQuery = seq(range(x)[1], range(x)[2], 0.1),
  plot = FALSE,
  sign = +1,
  ...
)
```

### Arguments

|  |  |
|----|----|
| `x` | x values representing the bandwidth values |
| `y` | y values representing the Moran's I statistic. |
| `df` | degrees of freedom for the smoothing spline. |
| `xQuery` | x values to be used for smoothing the original curve via a fitted spline. |
| `plot` | whether to plot the result. |
| `sign` | +1 for increasing values (knee) and -1 for decreasing values (elbow). |
| `...` | arguments passed to 'plot'. |

### Value

Returns a numeric, the calculated knee point representing the optimum bandwidth.

### References

Satopaa, Ville, et al. "Finding a" kneedle" in a haystack: Detecting knee points in system behavior." 2011 31st international conference on distributed computing systems workshops. IEEE, 2011. (doi: 10.1109/ICDCSW.2011.20)
