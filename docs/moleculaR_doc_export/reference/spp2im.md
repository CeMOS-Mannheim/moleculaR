# spp2im: Convert `analytePointPattern` to `im`

Source: `man/spp2im.Rd` | Package: moleculaR 0.9.7

## Convert 'analytePointPattern' to 'im'

### Description

A method to convert 'analytePointPattern' objects to 'im' objects.

### Usage

``` R
spp2im(obj, weighted = TRUE, rescale = FALSE, zero.rm = FALSE, ...)
```

### Arguments

|  |  |
|----|----|
| `obj` | S3 object of type 'analytePointPattern' (and 'spp'). |
| `weighted` | a logical, whether to scale points by their intensities. |
| `rescale` | logical, whether to scale the intensities of the output 'im' object to \[0,1\] interval. |
| `zero.rm` | for internal use only. |
| `...` | additional arguments passed to 'spatstat.geom::pixellate'. |

### Value

an object of type 'im' (see 'spatstat' documentation).
