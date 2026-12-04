# dsc: Dice Similarity Coefficient of two window objects

Source: `man/dsc.Rd` | Package: moleculaR 0.9.7

## Dice Similarity Coefficient of two window objects

### Description

This function Calculates the Dice similarity coefficient of two window objects of type 'owin' (see '?spatstat.geom::owin').

### Usage

``` R
dsc(win0, win1, winBackground = NULL, plot = FALSE)
```

### Arguments

|  |  |
|----|----|
| `win0` | a reference image object of type 'owin'. |
| `win1` | a second image object of type 'owin'. |
| `winBackground` | an optional bounding window of type 'owin' which acts as the background window for both 'win0' and 'win1'. This is only used for visualization. |
| `plot` | whether to plot the result. |

### Value

A numeric, the calculated Dice similarity coefficient.
