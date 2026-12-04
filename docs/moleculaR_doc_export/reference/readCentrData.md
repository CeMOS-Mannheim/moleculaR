# readCentrData: Read centroided MSI data

Source: `man/readCentrData.Rd` | Package: moleculaR 0.9.7

## Read centroided MSI data

### Description

Public convenience alias for \[readMsi()\]. Both processed and continuous imzML layouts are supported. The return value is now a native Cardinal object; no list of individual spectrum objects is constructed.

### Usage

``` R
readCentrData(path, verbose = FALSE, ...)
```

### Arguments

|  |  |
|----|----|
| `path` | Path to an imzML file with its matching ibd file. |
| `verbose` | Logical; show Cardinal reader progress. |
| `...` | Additional arguments to \[readMsi()\], including memory and run. |

### Value

A file-backed Cardinal MSI object by default. Import does not guess centroid status or peak-pick profile data.
