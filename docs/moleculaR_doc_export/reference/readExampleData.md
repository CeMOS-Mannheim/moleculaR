# readExampleData: Read the native example dataset

Source: `man/readExampleData.Rd` | Package: moleculaR 0.9.7

## Read the native example dataset

### Description

A reduced centroided 32-by-32 glioblastoma crop for import, extraction, plotting and probability maps. It cannot provide measured peak widths.

### Usage

``` R
readExampleData(memory = FALSE)
```

### Arguments

|          |                                                                  |
|----------|------------------------------------------------------------------|
| `memory` | Logical; load spectra into memory instead of using file backing. |

### Value

A list with msData (native Cardinal), fwhmObj (default FTICR), mtspc (annotations), sldb (the current bundled [`loadSwissDB()`](loadSwissDB.md) table), historical crop provenance and current databaseInfo. Packaged input files remain the source of file-backed spectra; no working-directory files are made.

### Examples

``` R
example <- readExampleData()
analyte <- searchAnalyte(788.5447, getFwhm(example$fwhmObj, 788.5447), example$msData)
```
