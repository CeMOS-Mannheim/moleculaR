# getFwhm: Get fwhm for a given m/z value

Source: `man/getFwhm.Rd` | Package: moleculaR 0.9.7

## Get fwhm for a given m/z value

### Description

This is a method for S3 class 'fwhm' to interpolate fwhm values.

### Usage

``` R
getFwhm(obj, mzVals)
```

### Arguments

|          |                                               |
|----------|-----------------------------------------------|
| `obj`    | S3 object of type 'fwhm'.                     |
| `mzVals` | m/z value (Da) at which to estimate the fwhm. |

### Value

returns a numeric, estimated fwhm at the given m/z.
