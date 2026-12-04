# analytePointPattern: analytePointPattern Class Constructor

Source: `man/analytePointPattern.Rd` | Package: moleculaR 0.9.7

## analytePointPattern Class Constructor

### Description

Extend a spatstat 'ppp' with intensity marks and analyte metadata. Use this public constructor to bring externally derived point patterns into moleculaR, or use [`ionImage2spp`](ionImage2spp.md) for numeric ion images.

### Usage

``` R
analytePointPattern(
  spp = NA,
  x = NA,
  y = NA,
  win = NA,
  intensity = NA,
  mzVals,
  metaData = list()
)
```

### Arguments

|  |  |
|----|----|
| `spp` | A spatial point pattern of type 'ppp' whose marks are a data.frame containing an intensity column. The constructor supplies a new idx column. |
| `x`, `y`, `intensity`, `win` | optional, either these arguments or 'spp' have to be supplied. |
| `mzVals` | Positive analyte masses or a descriptive label for image data. |
| `metaData` | a named list having additional attributes describing the individual masses in 'mzVals'. |

### Details

'mzVals' and 'metaData' are combined into a data.frame which becomes a class slot 'metaData'. This contains the 'mzVals' and possible other meta data with each row having a unique identifier 'idx' which then link 'metaData' with 'spp\$marks'.

### Value

An S3 object of type 'ppp' and 'analytePointPattern' with the following entries\

- regular 'ppp' entries: see 'spatstat' documentation for 'ppp' class.

- metaData: A data frame with meta data describing the points in 'spp\$marks'.
