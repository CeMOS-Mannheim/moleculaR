# Phase 6: public native utilities and package cleanup

Completed on Cardinal-dev from ba400cf within the recorded Windows/data scope.
Scientific decisions D026-D028 precede implementation in scientific-decisions.md.
The change log records each step. Phase 7 scale/platform acceptance remains open.

## Public utility audit

All pre-Phase-6 exported functions are retained. Utilities are documented and
available for other workflows; public constructors/image/comparison functions
are no longer labelled internal-only. The existing spatial simulator is now
exported. Native spectral helpers remain internal implementation details.

| Function | Phase 6 behavior |
|---|---|
| focusPlot | One selected Cardinal spectrum or numeric mz/intensity input; reads one pixel, keeps target/width/color pairing, plots Gaussian windows |
| superimposeNoise | Both native MSI classes, Gaussian/Poisson/artifacts/interference, explicit seed and theoretical mass insertion, new file-backed output |
| shrinkData / .shrinkData | Public discoverable name plus existing alias; inclusive mass windows, every acquired pixel retained, streamed native arrays |
| createSparseMat / sparseIntensityMatrix | Public explicit aligned-data numerical interchange; pixel rows, feature columns; never invoked automatically by extraction |
| readCentrData | Native readMsi alias supporting either imzML layout; changed return type is documented |
| recreateExData | Portable imzML/ibd plus model/annotation/lipid metadata; no automatic binning/filtering/normalization |
| readExampleData | Public native crop, preserved default calibration and ordinary metadata; no legacy RData load |
| estimateFwhm / normalizeIntensity / filterPeaks | Existing validated native implementations remain public; temporary legacy dispatch removed |
| searchAnalyte / batchAnalyteSearch / batchLipidSearch | Native-only spectral input; Gaussian, confirmation, batch/cache and lipid semantics retained |
| simulatespp / createHotspotWin | Public empirical marked spatial simulations and geometry, independent of MSI |
| gaussWeight | Same numeric weights; optional SVG export uses a standard graphics device and restores the caller's device |
| spatial/image/metadata utilities | Existing public APIs retained, including transformations, expressions, comparisons and lipid table organizers |

Unused internal searchLipid and commented S4 prototypes were retired. Native
extraction requires Cardinal objects; matrix interchange is not another backend.
Use explicit Cardinal alignment before feature-frequency filtering or full
sparse export. No new wrapper class replaces Cardinal's data structures.

## Numerical interpretation and storage

Default/custom FTICR predictions retain the frozen reference on a 2,001-point
grid; the original Phase 4 reference remains unchanged. All four noise methods
are compared against independently replayed ba400cf outputs on matching aligned
numerical spectra. New references are stored in
tests/fixtures/legacy/phase6/utilities.rds; no original fixture was regenerated.
Maximum absolute differences are zero for all four methods on both native
representations and for both FTICR curves. Raw evidence and its reproducible
script are phase6-utility-comparison.csv and validate-phase6-utilities.R.

Unaligned noise has an explicit definition: sum observed signal per target
interval for each acquired pixel, generate the established random distribution,
then add at the exact theoretical mass or specified interference offset.
Missing exact masses become new observations, including stored zero values.
This avoids global alignment and is not an equivalence claim for arbitrary
legacy binning. An undetected target fails explicitly. Noise/reference memory
grows with pixel and target counts; use modest target lists for simulation.

shrinkData keeps every observation in inclusive three-sigma intervals (about
1.274 FWHM) rather than the old nearest-peak match with a one-FWHM tolerance.
It can therefore differ at boundaries or where
multiple peaks occur. focusPlot fixes the old independent sorting of masses and
widths. Probability-map algorithms are unchanged; parsed expressions in
R/probMap.R are identical to the Phase 5 baseline, and frozen seeded numerical
references continue to test densities/classifications at their original tolerances.

Derived axes/intensities are written in double precision, one spectrum at a
time, after a deterministic length pass. Sources are not overwritten. New
MSImagingArrays retain pixel/run/experiment/general metadata and completed
processing history. A shared input's feature metadata is retained as source
provenance because changed individual axes cannot retain shared feature rows.
Extra spectral measurement arrays require an explicit transformation and are
rejected. Keep the two backing files accessible, or export with Cardinal.
Partial new files are removed on failure; existing destinations are refused.

The 13.8 MB runtime legacy RData bundle was retired after independent numeric
calibration/noise references were recorded. It remains at ba400cf and on the
preserved legacy history. Native crop/provenance assets were not regenerated.
recreateExData now publishes a self-contained native pair and metadata through
a guarded private staging directory. Its default FWHM source is explicitly the
preserved approximate FTICR model; a separate profile TSV enables measured fits.

## Documentation and dependencies

The active README and evaluated walkthrough demonstrate native import, width
models, single/collective maps, theoretical lipid queries and public utilities.
Historical vignette copies/images stay in the repository but are excluded from
package builds. All public help, Collate and NAMESPACE are regenerated with
roxygen2; exported utility names are retained. Malformed old parameter tags and
S3 signatures are corrected without changing spatial calculations.

DESCRIPTION and renv.lock remove MALDIquant/MALDIquantForeign and unused direct
Shiny theme/widget/parallel dependencies. S4Vectors is declared for its exported
metadata accessor; standard R namespaces are declared for existing functions.
The lockfile is derived from declared runtime/suggested dependencies and
development tools, not every package installed in the legacy-capable library.
It also reconciles already-installed S7/sass/shiny/terra versions; these packages
were not upgraded by this phase. rmarkdown 2.32 and tinytex 0.62 were added in
project storage to permit actual vignette builds; no global library was edited.

Historical fixture generators require a separate legacy-capable environment.
Ordinary regression tests read native numeric references and do not load either
legacy package. Frozen legacy R sources stay in the repository and are excluded
from the runtime source archive; their numerical fixtures remain in the archive.

## Validation scope

The new tests cover exports, numeric/native focused plots, exact noise references,
unaligned insertion, metadata, sparse orientation, empty spectra/features,
inclusive boundaries, source immutability, failed-write cleanup, portable example
regeneration, SVG device lifecycle and reproducible public spatial simulation.
Existing native extraction, preprocessing, Shiny and scientific fixtures remain.

Run the source suite with docs/Cardinal-migration/run-tests.R. Run
docs/Cardinal-migration/validate-phase6.R for a source-archive build/check in an
isolated library where MALDIquant and MALDIquantForeign are unavailable. This
also builds the native vignette and executes installed tests/examples.
Both final source and installed-package suites pass **981 assertions across
57 tests**, with zero failures, errors, test warnings or skips. This includes
160 assertions across nine new public-utility tests. The built source archive
installs and `R CMD check --no-manual` reports **Status: OK: zero errors,
warnings and notes**. All four standalone regression scripts, examples, the
native HTML vignette build and its independent check rebuild pass. The previous
10 warning/2 note categories are resolved. No test tolerance was loosened.

phase6-environment.txt records the isolated dependency library and unavailable
legacy packages. package-build.txt/package-check.txt contain the final reports;
test-results.csv contains per-test source results. Dependency-index connectivity
and newer-build startup notices are recorded separately from check/test warning
categories. No runtime or test installation of either legacy package is needed.

Installed package size is 38.7 MB, compared with the Phase 5 report's 51.7 MB,
primarily because the retired runtime RData is no longer packaged. This is a
package-size observation, not an MSI execution memory benchmark. Original
scientific fixtures, native crop/provenance and calibration assets are unchanged.

Validation targets Windows/R 4.6.1, Cardinal 3.14.0 and matter 2.14.0. Manual PDF
generation remains disabled; the HTML walkthrough is built and evaluated.
No Phase 7 large-acquisition, browser-automation, cross-platform or broad
biological equivalence claim is made. Utilities are bounded in transient spectra,
but output size, target matrices and downstream spatial work retain independent
memory costs. No new large-scale performance claim accompanies this cleanup.
