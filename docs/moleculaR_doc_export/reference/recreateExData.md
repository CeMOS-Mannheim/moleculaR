# recreateExData: Export a portable native example dataset

Source: `man/recreateExData.Rd` | Package: moleculaR 0.9.7

## Export a portable native example dataset

### Description

Prepare a dataset for examples or other MSI workflows. No global alignment, frequency filter or normalization is performed implicitly.

### Usage

``` R
recreateExData(
  pathToImzml,
  pathToSingleSpctr = NULL,
  pathToSldb = NULL,
  pathToMtspc = NULL,
  shrink = TRUE,
  saveTo = getwd(),
  header = FALSE
)
```

### Arguments

|  |  |
|----|----|
| `pathToImzml` | Path to a known-centroided imzML/ibd pair. |
| `pathToSingleSpctr` | Optional separate profile TSV for measured FWHM. NULL uses the preserved default FTICR model. |
| `pathToSldb` | Optional raw/filtered SwissLipids TSV; NULL uses the newest bundled [`loadSwissDB()`](loadSwissDB.md) table. |
| `pathToMtspc` | Optional annotation CSV with mz (METASPACE exports accepted). |
| `shrink` | Logical; retain annotation mass windows using [`shrinkData()`](shrinkData.md). |
| `saveTo` | Existing output directory. Existing example files are refused. |
| `header` | Logical; whether the separate profile TSV has a header. |

### Value

Invisibly, a list with imzML and metadata paths. The imzML/ibd pair and example-metadata.rds together form a portable dataset. The metadata file contains the FWHM model, annotation masses, species table and provenance; it contains no live Cardinal object or temporary input path.

### See Also

[`readExampleData()`](readExampleData.md), [`readMsi()`](readMsi.md)
