# Dependency and data representation audit

## Phase 6 update (2026-12-02)

Runtime spectral input is now Cardinal-only. The previous export surface is
retained, with public shrinkData, readExampleData and simulatespp added. Public
utility help is no longer labelled internal-only. The old native/legacy dispatch
branches and unused internal searchLipid/commented S4 prototypes are removed.

| Previously dependent utility | Native replacement and scope |
|---|---|
| focusPlot | One selected Cardinal spectrum or numeric mz/intensity input; Gaussian overlays; paired target/width/color sorting |
| superimposeNoise | Native target reference extraction and exact-mass addition; both classes; file-backed arrays; explicit matrix output remains optional |
| .shrinkData | Existing alias plus public shrinkData; inclusive target intervals with per-spectrum axes |
| createSparseMat | Explicit aligned Cardinal feature-block export, never a main-workflow prerequisite |
| sparseIntensityMatrix | Public numerical constructor retained without any spectral package dependency |
| readCentrData | Native readMsi alias; no layout-based centroid assumption |
| recreateExData | Portable native pair plus metadata/model export with source preservation |
| estimateFwhm/normalizeIntensity/filterPeaks | Validated native paths retained; legacy adapters removed |
| source example data/tests | Native crop and numeric references replace runtime legacy RData/replay |

DESCRIPTION and the selected renv dependency closure contain neither legacy
spectral package. S4Vectors is a direct dependency for general metadata access;
unused Shiny theme/widget/parallel imports are removed. Tests use frozen native
numeric references. Frozen legacy code and historical walkthroughs remain in
the repository/Git history, excluded from the runtime source archive. References
to the historical picker and optional provider array conventions are prose,
not executable calls. Only the explicit matrix interchange/noise-returnMat path
uses the retained spmat/mzAxis structure. All probability-map extraction uses
native Cardinal spectra. See phase-6.md for scientific differences and validation.

## Historical starting audit and subsequent updates

Starting commit: `ce10618b608e840f888bb71bb68794c8b44535ab` on `Cardinal-dev`.
Preserved as `legacy/MALDIquant-reference`. Audit covers R, inst, vignettes,
tests, DESCRIPTION, NAMESPACE, and repository-wide searches for peak processing.

| Area | Dependencies and assumptions | Migration action |
|---|---|---|
| DESCRIPTION / NAMESPACE | MALDIquant imported; MALDIquantForeign suggested; explicit Collate; generated exports | Add Cardinal and APIs directly called; preserve old dependencies until validated cleanup |
| readCentrData | XML first-50-line continuous check; importImzMl returns MassPeaks | Add readMsi; retain old reader for now |
| readSingleSpect | Two-column TSV becomes MassSpectrum | Numeric input rewrite in phase 4 |
| createSparseMat / S3classes | All masses/intensities unlisted; global union axis; pixels by features; Matrix dgCMatrix | Bypass for Cardinal; retain reference utility |
| searchAnalyte | match.closest for confirmation and inclusive nearest-index span; dense selected columns; global mean denominator | Add strict Cardinal extraction; document boundary and mean differences |
| batchAnalyteSearch | Temporary sparse path still uses coordinates/mzAxis and mclapply | Phase 3 adds native Cardinal pixel chunks, sparse query results, BiocParallel and optional cache |
| batchLipidSearch / legacy-searchLipid | Sparse assumptions remain on the temporary path and archived searchLipid | Phase 3 routes native lipid/adduct queries through the shared batch engine and preserves metadata |
| normalizeIntensity | MALDIquant intensity setters; mergeMassPeaks; exact shared feature matching; IS imputation | Phase 4 validate factors/scaling and missing-standard policy |
| filterPeaks | Creates sparse matrix; stored-entry frequencies via diff(@p); keeps >= threshold; reconstructs MassPeaks/FWHM metadata | Aligned Cardinal filtering in phase 4; code threshold differs from prose <= statement |
| estimateFwhm | MassSpectrum/MassPeaks tests/accessors, SuperSmoother peak detection, match.closest, numeric half-height interpolation | Preserve fitting/defaults; replace adapters and validate peak selection in phase 4 |
| useDefaultFwhm / getFwhm | FTICR interpolation loads bundled processed-example-Data; no peak processing in default path | Preserve numerical reference independently before data cleanup |
| gaussWeight | Base Gaussian density ratio | Preserve unchanged |
| createSpatialWindow | x/y pixel grid -> polygonal owin; optional explicit pixelSize; no spectral dependency | Reuse with all acquired coordinates |
| ionImage2spp | Numeric image/array and optional msiSlices centre attribute; no runtime MALDIquant calls | Preserve; MALDIquant examples/tests retained for now |
| probMap / superImposeAnalytes / subsetAnalytes | ppp marks and metadata identifier linkage, spatial window; no spectral objects | Preserve unchanged and compare scientific fields with fixed seeds |
| plotting-functions / superimposeNoise | MALDIquant plotting; sparse axes; reconstruction of MassPeaks | Later migration needed, outside first milestone |
| recreateExData | Legacy import/binning/filtering/sparse conversion and .shrinkData accessors | Phase 6; preserve FTICR data first |
| runShiny / inst/shiny | Launcher independent; apps build sparse data, snap targets to mzAxis, use MALDIquant coordinates | Phase 5; package-app already copies paired uploads into session storage, preserve that work |
| vignettes | Walkthrough Rmd, R and .orig demonstrate legacy objects and pipeline | Phase 6 update active workflows |
| tests | Interactive/manual FWHM scripts and standalone ionImage2spp regression; no testthat harness | Add dedicated automatic Cardinal tests and immutable legacy fixtures |
| classDefinitions | Commented proposed S4 classes only | No runtime dependency |

Cardinal shared-axis matrices are **features by pixels**, the transpose of the
legacy sparse representation. Arrays have individual mass axes and must not be
forced through global alignment. File-backed arrays must remain authoritative;
never unlist the complete dataset or convert its full intensity matrix.

Additional audit hits in man/README and bundled data are documentation or legacy
fixtures; they still require the phase 6 cleanup audit. Local `.package.references`
contains supplied documentation, not package runtime code. Raw external imzML/ibd
pairs are available in ignored `data-external/`; synthetic fixtures and generated
small imzML pairs provide redistributable first-milestone coverage.

## Intermediary update after the first milestone

Removed `R/manualSpatstatImport.R`, its documentation topic, and its Collate /
roxygen include references. Runtime `import::here()` and the `spatstat`
meta-package dependency are replaced by explicit child-package calls and direct
Imports for spatstat.geom, spatstat.explore, spatstat.random, and spatstat.utils.
The qualification pass updated 94 parser-identified references without changing
their normalized parsed expressions. Two additional string-based simulation
lookups now pass `spatstat.geom::union.owin` and `spatstat.geom::setminus.owin`
directly to `do.call()`. Existing explicitly namespaced calls are preserved.

The legacy source fixture remains unchanged. Its private replay environment
provides only ppp, owin, and as.polygonal; production namespaces no longer contain
copied spatstat functions or installed-package enumeration objects.

## Phase 3 update (2026-11-25)

`R/msi-extractIons.R` owns multi-query extraction, query validation and
deduplication, sparse result assembly, optional caching, pixel chunk sizing,
BiocParallel backend ownership, common spatial preparation and lipid query
metadata. Both public batch functions dispatch native MSI objects there; legacy
sparse implementations remain intact. No Cardinal dataset is converted into a
global spectral matrix. The result matrix contains extracted query values only.

The cache reads backing-file paths through `matter::path()`, so matter moves
from Suggests to Imports with the already-validated version floor. No package
version or lockfile changes are required. Spectral metadata use the exported
`ProtGenerics::spectraData()` accessor and integer indexing; coercing the entire
S4 metadata table to a list would invoke an unnecessary optional IRanges path.
New source is included in Collate and batch help is generated through roxygen2.
See `phase-3.md`, the new batch regression file, and `batch-benchmark.csv` for
the validation and measured scope.

## Phase 4 update (2026-11-25)

- `readSingleSpect()` returns validated numeric profiles and supports explicit
  header handling. `estimateFwhm()` accepts numeric profiles/tables, sampled
  Cardinal profile data and precomputed widths. Native detection uses Cardinal;
  numeric half-height interpolation and existing curve fits remain separate.
- The FTICR default loads only `inst/extdata/fticr-fwhm-reference.rds`, containing
  native calibration knots/options. It no longer loads the legacy MSI bundle.
- `msi-preprocessing.R` adds native TIC/RMS/reference rescaling through the same
  exported matter functions as Cardinal, custom median/fold-change methods,
  bounded feature-reference blocks, streamed double-precision intensity output,
  factor/history metadata and inclusive aligned frequency filtering.
- Old normalization/estimation/filtering input paths remain compatibility code;
  the new native path is tested with legacy picker/spectrum constructors disabled.
  No dependency versions or renv.lock records changed. `probMap()` is unchanged.
- Worker startup exposes project libraries only during internally owned startup.
  Typed Cardinal byte budgets are distinguished from plain record counts in
  feature workspace and batch pixel sizing. New files are included in Collate;
  modified public help is regenerated through roxygen2.
- Real width/picker evidence uses only the separate profile TSV. Provided
  reduced centroided imzML supports extraction/map/storage checks only. See
  `phase-4.md` and its CSV evidence for measured differences and limitations.

## Phase 5 update (2026-11-25)

- Both Shiny entry points now use `shiny-cardinal.R` and `shiny-cardinal-data.R`:
  native session-owned Cardinal arrays, guarded temporary-file lifecycle, explicit
  FWHM/run/ROI/preprocessing settings, existing batch/cache APIs and unchanged
  probability-map algorithms. No app runtime imports legacy spectra, builds a
  global sparse matrix or shared mass axis, or snaps theoretical masses.
- The cropped native example, numeric annotations and slim/full species metadata
  live in `inst/extdata/shiny-example/`. The one-time generator uses the preserved
  legacy bundle; app runtime uses only the native pair and ordinary data frames.
  The old bundle/functions remain for Phase 6 example/vignette/API cleanup.
- The separate profile TSV is the only app source for measured widths. Measured
  fitting uses all valid Cardinal-picked widths, avoiding random subsampling.
  Centroided/unknown-status MSI cannot enter this route. Normalization uses native
  Phase 4 methods and private intensity files, always starting from the copied
  source. Default FWHM calibration remains unchanged.
- CSV/RDS/PNG downloads serialize portable spatial results and provenance,
  without a live experiment or private upload paths. The two old standalone app
  implementations and their legacy mocked-upload regression are replaced by one
  tested module and installed native app smoke tests. No dependency versions,
  lockfile records, spatial algorithms or immutable reference fixtures changed.
- See `phase-5.md`, `test-cardinal-shiny.R` and `phase5-benchmark.csv` for validation,
  intentional behavior changes, performance scope and remaining release work.
