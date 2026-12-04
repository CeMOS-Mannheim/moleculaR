# im2spp: Convert `im` to `analytePointPattern`

Source: `man/im2spp.Rd` | Package: moleculaR 0.9.7

## Convert 'im' to 'analytePointPattern'

### Description

A method to convert 'im' objects to 'analytePointPattern' objects.

### Usage

``` R
im2spp(obj, win, rescale = FALSE, zero.rm = TRUE, mzVal = "mz")
```

### Arguments

|  |  |
|----|----|
| `obj` | S3 object of type 'im'. |
| `win` | S3 object of type 'owin' representing the window or the resulting 'analytePointPattern' object. |
| `rescale` | logical, whether to scale the intensities of the output 'im' object to \[0,1\] interval. |
| `zero.rm` | for internal use only. |
| `mzVal` | optional, the m/z value of the analyte represnted in 'obj'. |

### Value

an object of type 'analytePointPattern'.
