# fwhm: fwhm Class Constructor

Source: `man/fwhm.Rd` | Package: moleculaR 0.9.7

## fwhm Class Constructor

### Description

This constructs a 'fwhm' object which stores information about the calculated full width half maximum. Use this constructor with a custom interpolator or \[estimateFwhm()\].

### Usage

``` R
fwhm(fwhmInterpolator, peaks = NA_real_, fwhmVals = NA_real_)
```

### Arguments

|  |  |
|----|----|
| `fwhmInterpolator` | A function that is used to find fwhm value for any given m/z. |
| `peaks` | The m/z values of the peaks of a single spectrum. |
| `fwhmVals` | The corresponding fwhm values in Da. |

### Value

An S3 object 'fwhm' with the following entries\

- fwhmInterpolator: A function that is used to find fwhm value for any given m/z.

- peaks: The m/z values of the peaks of a single spectrum that were used for fwhm calculation.

- fwhmVals: The corresponding fwhm values in Da.
