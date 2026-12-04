# runShiny: Run a companion Shiny application

Source: `man/runShiny.Rd` | Package: moleculaR 0.9.7

## Run a companion Shiny application

### Description

Launches the Cardinal-based upload/example application or the example alone. MSI inputs must be a matching, known-centroided imzML/ibd pair. Spectra remain file-backed in private session storage. Choose an approximate instrument FWHM model or upload a separate profile spectrum TSV for measured widths; reduced centroided MSI is unsuitable for peak picking or width estimation. Each session supports run/ROI selection, optional Cardinal normalization, single-analyte and collective maps, grouped lipid searches and portable CSV/RDS/PNG downloads. Copied uploads and derived files are removed on exit. The bundled example is a reduced 32-by-32 coordinate crop.

### Usage

``` R
runShiny(app)
```

### Arguments

|  |  |
|----|----|
| `app` | Character scalar: `"package-app"` (upload and example tabs) or `"example-app"` (example only). |

### Value

Runs the application until interrupted. Press Ctrl+C or Esc to quit.
