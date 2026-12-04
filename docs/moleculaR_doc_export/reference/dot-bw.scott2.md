# .bw.scott2: Calculate Gaussian bandwideth - `scott`

Source: `man/dot-bw.scott2.Rd` | Package: moleculaR 0.9.7

## Calculate Gaussian bandwideth - 'scott'

### Description

This function Calculate Gaussian bandwideth based on Scott's rule of thumb. Note that this function is already available in recent `spatstat` versions (see `?.bw.scott`). This is used internally in 'moleculaR::probMap'.

### Usage

``` R
.bw.scott2(X, isotropic = FALSE, d = NULL)
```

### Arguments

|  |  |
|----|----|
| `X` | A point pattern (object of class `ppp`). |
| `isotropic` | Logical value indicating whether to compute a single bandwidth for an isotropic Gaussian kernel (isotropic=TRUE) or separate bandwidths for each coordinate axis (isotropic=FALSE, the default). |
| `d` | Optional spatial dimension; inferred from X when omitted. |

### Value

A numeric, estimated Gaussian bandwidth.
