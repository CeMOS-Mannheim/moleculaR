# superimposeAnalytes: Superimpose analytePointPatterns

Source: `man/superimposeAnalytes.Rd` | Package: moleculaR 0.9.7

## Superimpose analytePointPatterns

### Description

Superimpose any number of point patterns of type 'ppp' and 'analytePointPatterns'.

### Usage

``` R
superimposeAnalytes(pppObjs, spWin = NULL, check = TRUE)
```

### Arguments

|  |  |
|----|----|
| `pppObjs` | a list of any number of 'ppp' and 'analytePointPatterns' objects. |
| `spWin` | the spatial window where all points will be projected. |
| `check` | logical, passed to 'spatstat.geom::superimpose.ppp'. |

### Value

An analyte point patter of type 'ppp' and 'analytePointPattern' containing all supplied analytes.
