# Source organization and readability

Decision D030 follows the completed Phase 6 migration. It changes source
ownership and presentation while preserving the package's public API and
scientific calculations. The comparison baseline is `f62b87a`.

## Find an implementation

Each independent public function lives in `R/<functionName>.R`, with its
documentation, implementation and private helpers. Small S3 methods remain
beside the constructor they serve. Two existing public names are exceptions:
`.shrinkData` remains a compatibility alias beside `shrinkData`, and
`.bw.spAutoCorr` remains exported from `bw-spatial-autocorrelation.R`.

| Responsibility | Current source |
| --- | --- |
| Normalization and its factors/reference/scaling | `R/normalizeIntensity.R` |
| Peak-frequency filtering | `R/filterPeaks.R` |
| Single-analyte spatial extraction | `R/searchAnalyte.R` |
| Measured FWHM, peak-width interpolation and smoothing | `R/estimateFwhm.R` |
| Instrument approximations | `R/useDefaultFwhm.R` |
| Independent spatial, image, plotting and simulation utilities | Their named files, such as `ncc.R`, `spp2im.R`, `plotImg.R`, `simulatespp.R` and `createHotspotWin.R` |
| Spatial constructors and small S3 methods | `analytePointPattern.R`, `fwhm.R`, `molProbMap.R`, `sparseIntensityMatrix.R`, `lipidSearchList.R` |
| Probability mapping and its private statistical helpers | `R/probMap.R` |
| Direct MSI-to-map convenience workflows | `R/MPM.R`, `R/CPPM.R`; shared progress/option helpers in `R/map-workflows.R` |
| Public knee/elbow analysis and its private geometry | `R/kneePoint.R` |

The former `.normalizeCardinal`, `.filterCardinalPeaks`,
`.searchCardinalAnalyte` and `.estimateNativeFwhm` dispatch layers each served
one public owner. Their implementations are now inside that public function.
The default-model branch of `estimateFwhm` returns early, followed by the
measured-data pipeline. Existing public compatibility wrappers remain supported.

## Shared modules

Keep a helper in a shared module when several operations use its contract.
Do not introduce a separate file for every tiny private helper.

| Module | Shared responsibility |
| --- | --- |
| `msi-accessors.R` | Native object recognition, coordinates, runs, pixel selection and one-spectrum access |
| `msi-validation.R` | Object/signal/profile/query validation and nearest verified mass |
| `msi-processing.R` | Processing queue checks, bounded feature blocks and history |
| `msi-parallel.R` | Backend selection and owned worker startup |
| `msi-storage.R` | Backing-file identity and streamed derived spectral output |
| `msi-extractIon.R`, `msi-extractIons.R` | Single-query and shared-pass spectral engines |
| `msi-batch.R` | Domain/query preparation and spatial assembly used by both public batch searches |
| `spatial-intensity.R` | Spatial intensity rescaling used across plotting, comparisons and conversions |
| `annotation-helpers.R` | Annotation CSV reading shared by Shiny and example export |

The empty spatial-result helper is now `.emptyAnalytePointPattern`, correcting
the old `.craeteEmptySpp` spelling. The annotation reader is
`.readVerifiedMasses`, replacing `.shinyAnnotations` to reflect both callers.
These are private names; no public export was renamed or hidden.

Shiny is organized into `shiny-cardinal-ui.R`, `shiny-cardinal-server.R`,
`shiny-session.R`, `shiny-initialize.R`, `shiny-analysis.R` and
`shiny-downloads.R`. The two installed app scripts remain small launchers.
The unused, comment-only logo sketch moved from `R/icon.R` to
`extras/icon-sketch.R`.

## Readability conventions

- Use four spaces, consistent operators/argument spacing and explicit braces
  for function bodies, conditional branches and loops.
- Separate validation, data preparation, calculation and result assembly with
  short comments where those stages need explanation.
- Explain scientific choices, bounds, pixel/feature orientation, random draw
  order, backing-file lifetime and reactive invalidation. Avoid comments that
  merely repeat a function name or assignment.
- Keep useful public functions exported and documented for independent use.
  Private infrastructure stays private because it coordinates internal state.
- Remove commented-out alternative implementations; Git retains their history.
- Do not reformat frozen scientific reference sources or archived walkthroughs.

`styler` 1.11.0 with `indent_by = 4` supplied the initial formatting, followed
by explicit control-flow blocks and a manual comment/documentation review.
It is a project-local development tool, not a package dependency. The existing
test sources were formatted as well; assertions, fixtures and tolerances remain
unchanged. New work should follow these conventions without adding runtime
formatting dependencies.

## Verification

Run from the repository root:

```r
# Rscript --vanilla docs/Cardinal-migration/audit-source-refactor.R
# Rscript --vanilla docs/Cardinal-migration/run-tests.R
# Rscript --vanilla docs/Cardinal-migration/validate-phase6.R
```

The historical source audit compares all 139 runtime function definitions and
module-level expressions at the readability commit `cb85315` to the baseline
`f62b87a`. Both ends are pinned so subsequent features do not broaden the
exceptions or invalidate the historical evidence. Its explicitly declared exceptions
are the four inlined wrappers and two private helper renames above. It ignores
only formatting syntax: assignment spelling and redundant single-statement
braces/parentheses. Calls, constants, arguments and statement order must match.
It also checks all 47 exported signatures, existing test/launcher expressions,
and the unchanged frozen sources and native example/calibration assets.
`source-refactor-audit.csv` maps each definition's former and current file.

`tests/fixtures/public-api.rds` records the baseline exported formal arguments
as pairlists, without functions or spectral data. `test-public-api.R` protects
those exports and signatures in source and installed-package checks. Existing
scientific regressions remain the numerical evidence; a parsed-source audit
does not replace execution tests. Validation results are recorded in the change
log and `test-results.csv`/`package-check.txt`.

This work makes no new performance or cross-platform claim. The Phase 7 scale
and platform work remains separate.

## Subsequent public utilities

`R/aggregateSpectrum.R` owns the ROI spectrum utility, its private pixel-selection
helper and temporary FWHM-derived array binning. Shared-axis rows are retained;
arrays use a selected-pixel lazy Cardinal sum-bin view. `focusPlot` delegates its named-only aggregation options
to that public function; both help pages describe and link to the other workflow.
The feature-block helper accepts a selected pixel count to avoid a whole-matrix
subset before bounded reads. Original callers retain the same default budget.
The Phase 6 API fixture remains frozen; its compatibility test separately records
the new export and named-only plotting options. Its original positional calling
convention is retained; fwhm may now be omitted when fwhmObj supplies the widths.

`R/normalizeIntensity.R` computes IS factors before writing any output. Its
private spatial helper resolves missing/zero IS factors from original positive
donors within each run using compiled nearest-neighbour searches, expanding only
for distance ties. The write pass applies the completed vector and records raw
factors, applied factors, donor input indices and replacement flags.
