# ncc: Normalized cross correlation

Source: `man/ncc.Rd` | Package: moleculaR 0.9.7

## Normalized cross correlation

### Description

This function Calculates the normalized cross correlation between two images of type 'im' (see 'spatstat' documentation).

### Usage

``` R
ncc(im0, im1)
```

### Arguments

|       |                                        |
|-------|----------------------------------------|
| `im0` | a reference image object of type 'im'. |
| `im1` | a second image object of type 'im'.    |

### Value

A numeric, the calculated normalized cross correlation
