# downloadExData: Download example MSI data

Source: `man/downloadExData.Rd` | Package: moleculaR 0.9.7

## Download example MSI data

### Description

This downloads an example dataset for package illustration and development.

### Usage

``` R
downloadExData(path = tempdir())
```

### Arguments

|  |  |
|----|----|
| `path` | a character string, path to the directory where the downloaded file is saved. Defaults to `tempdir()`. The dataset is save as `moleculaR-example-data.imzML`. |

### Value

Returns the path to the downloaded example data file.
