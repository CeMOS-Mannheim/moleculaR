# Scientific and architectural decisions

## 2026-11-23 — D001: migration boundary and temporary legacy support

Cardinal owns spectral data; existing moleculaR point patterns and `probMap()`
own spatial analysis. Add a Cardinal path to `searchAnalyte()` while preserving
the legacy sparse path temporarily for regression and existing callers. Do not
change `probMap()`, `gaussWeight()`, the FWHM models, or preprocessing in this
milestone. Remove legacy dependencies only in the validated cleanup phase.

## 2026-11-23 — D002: mass selection

For Cardinal input select measured masses with `abs(mz - m) <= 3 * sigma`,
where `sigma = fwhm / (2 * sqrt(2 * log(2)))`. Both endpoints are inclusive.
Do not add peaks outside this interval by rounding to nearest global indices.
Legacy nearest-index selection is retained only on the temporary sparse path.
Boundary fixtures must quantify the resulting difference. No extra tolerance
or normalization is applied. Gaussian weights use existing `gaussWeight()`.

## 2026-11-23 — D003: explicit mean semantics

For `MSImagingArrays`, mean uses the number of measured peaks in that spectrum's
selected interval (including explicitly stored zeros). An empty interval returns
zero. For `MSImagingExperiment`, mean uses the number of selected shared features,
including zeros, preserving its aligned-data interpretation. This may differ
between representations when absent peaks become zero-filled shared features.
Reconstructing a global feature axis for unaligned means would defeat the target
architecture. Document and test this intentional scientific/API difference.

## 2026-11-23 — D004: processing and input validity

Require callers to execute queued processing with `Cardinal::process()` before
extraction. `spectrapply()` otherwise ignores those operations in Cardinal 3.14.0.
Inspect the queue using `ProtGenerics::processingData()` (not exported by
Cardinal). The centroid-status accessor is also `ProtGenerics::centroided()`.
Never process implicitly, reset queues, or peak-pick centroided data.
Require known centroided status for extraction; import also accepts profile or
unknown status for explicit subsequent processing. Reject non-finite or negative
intensities and non-finite/non-positive masses rather than silently imputing or
discarding them. Permit duplicate or unsorted measured masses; aggregate every
selected observation. Reject invalid/ambiguous spatial coordinates, multiple
runs, and varying spatial z for a single two-dimensional point pattern.

## 2026-11-23 — D005: spatial domain and annotations

Keep spectrum order and coordinates together. Construct a common tissue window
from all acquired pixels, including analyte zeros. Use existing spatial window
construction without physical scaling. Users can supply a valid window when
coordinate spacing cannot be inferred; validate that it contains all acquired
pixel centres. Omit zero-intensity analyte points and preserve the legacy empty
`ppp` return convention. Annotation matching uses nearest absolute mass within
the same tolerance, breaking ties by original input order; `NA` scalar means
no supplied annotations and an empty numeric vector means no confirmations.

## 2026-11-23 — D006: environment and dependency preference

Use the stable Bioconductor 3.23 / R 4.6 environment and Cardinal 3.14.0.
Keep installation inside `renv/library/cardinal-migration` and leave user/global
libraries and the old lockfile untouched until the environment is validated.
After `BiocManager::valid()` returned TRUE, updated the root lockfile and pinned
Bioconductor source records to the official 3.23 release. The pre-migration
lockfile remains available at the preserved starting commit.
Prefer Bioconductor packages where suitable alternatives exist; use BiocParallel
serial execution initially, and ProtGenerics for its exported processing accessor.
No direct matter dependency is needed for implementation; it is used in tests
and performance verification of file-backed storage. Reference documentation:
[Bioconductor installation](https://bioconductor.org/install/) and
[Cardinal 3.23 package page](https://bioconductor.org/packages/3.23/bioc/html/Cardinal.html).

## 2026-11-23 — D007: observed Cardinal runtime differences

In installed Cardinal 3.14.0, `subsetPixels()` calls two-dimensional indexing
even for arrays, whose subset method requires its first index. Use native
class-appropriate indexing in `.msiSelectPixels()` and expose exact run-name
selection through `readMsi(run = ...)`. Existing arrays can be subset with
`x[Cardinal::run(x) == "sample"]`; experiments use the pixel column index.

Cardinal's default TIC normalization rescales the example spectra, producing
selected sums 3 and 0.75 rather than division-only sums 1 and 0.25. The first
milestone honors already-processed intensities without changing this behavior.
Normalization equivalence remains a separate phase 4 task.

Single-run imzML export/import can replace its run label with the filename.
Test reader metadata against direct Cardinal reading of the same file, rather
than assuming that Cardinal's writer preserves an original in-memory run label.
`readMsi(check = TRUE)` promotes reader warnings to errors: Cardinal otherwise
only warns about corrupt binaries. Default `check = FALSE` keeps Cardinal's
fast import behavior and delays binary read errors until spectral access.

## 2026-11-23 — D008: round-trip fixture precision

The installed CardinalIO writer defaults to `intensity.type = "float32"` and
`mz.type = "float64"`. Writing the double-precision legacy fixture with those
defaults changes spectral inputs and produces small density differences around
1e-10 after an imzML round trip. This is a storage-precision difference, not
an extraction discrepancy. Generate controlled regression pairs explicitly
with `intensity.type = "float64"`; verify imported intensities and retain the
original 1e-10 scientific comparison tolerance. Production import preserves
the input file's precision; it does not rewrite or modify the source data.

## 2026-11-23 — D009: explicit spatstat dependencies and readable source

Retire the release-era dynamic importer. Resolve each used spatial function
against the installed child-package exports and call its owner explicitly:
`spatstat.geom`, `spatstat.explore`, `spatstat.random`, or `spatstat.utils`.
Declare those direct dependencies and remove `import` and the `spatstat`
meta-package from runtime dependencies. Standard generics such as
`summary(window)` retain ordinary S3 dispatch; a direct method call uses its
owner, for example `spatstat.geom::summary.owin(window)`.

This intermediary changes name resolution and source readability only. Preserve
spatial algorithms, parameters, data structures, and saved numerical fixtures.
Verify the qualification pass by comparing parsed expressions after removing
the namespace prefixes, then rerun numerical and spatial regressions. Replay
the immutable legacy source in a test-only environment with its three historical
geometry bindings; do not reintroduce runtime dynamic imports.

Expand comments, argument layouts, and validation blocks in the new Cardinal
helpers and development scripts so their purpose, data flow, memory behavior,
and scientific conventions can be followed without reconstructing the migration.

## 2026-11-25 — D010: batch extraction and output semantics

Phase 3 visits each spectrum once per batch, evaluates all unique (mass, FWHM)
queries there, and stores positive results as a sparse pixel-by-query matrix.
Pixel chunks bound transient spectral/results storage; output memory still
grows with the number of detections. Obtain the default pixel chunk size from
Cardinal's configured chunk size or number of chunks; expose an explicit
`chunkSize` override for reproducible tuning. Never build a global spectral
matrix. Shared experiments retain the union of queried feature rows, including
zeros for their mean denominator. Arrays retain their observed-peak denominator.

Batch results must match repeated single-analyte searches, including inclusive
boundaries and windows overlapping the edge of the measured mass range. Do not
discard a query solely because its centre lies outside that range. Missing
(`NA`) targets are skipped; non-positive/non-finite supplied targets or invalid
model widths are errors. Empty/no-detection batches return an empty ppp. Retain
input order and duplicate query metadata, while deduplicating spectral work.
Lipid metadata follow database row order and the established M-H, M+H, M+Na,
M+K adduct order. Use the same three-sigma confirmation rule as single search;
the legacy FWHM-only database prefilter must not discard valid confirmations or
duplicate database rows. The temporary legacy APIs remain unchanged.

Serial execution remains the default. Expose BiocParallel configuration and
map explicit `numCores > 1` to a cross-platform SnowParam, with equivalence tests
and timing comparisons before recommending it. Caller-owned backends retain
their lifecycle; stop only backends started internally for this call.

## 2026-11-25 — D011: optional bounded extraction cache

An optional caller-owned environment retains only the last extraction and its
key. The key includes the native object (spectra, coordinates, run/ROI,
representation, metadata and processing state), requested masses and evaluated
FWHM values, aggregation and mass-selection rule, and backing-file paths,
sizes and modification times. Query annotations and lipid labels are reapplied
to cached intensities. Do not cache generated point-pattern IDs or spatial maps.
Use matter's exported path accessor for backing-file provenance and declare
matter as a direct dependency. Check file state again before saving a result.

Backing data must remain immutable while in use. File statistics do not detect
external rewrites that preserve both size and timestamps; callers must clear or
replace the cache after such edits. No full-file hashing or spectral conversion
is performed to create a cache key. Changing normalization, run/ROI, target,
width, representation, ordinary file timestamps or intensity values invalidates
the entry. The cache is opt-in, session-local and not a durable artifact.

## 2026-11-25 — D012: independent FTICR calibration

Extract the original interpolator's numeric x/y knots, interpolation method,
endpoint values and options, together with its measured masses/widths, into a
small native RDS under inst/extdata. Reconstruct it using stats::approxfun and
retain the existing positive multiplicative resolving-power calibration. Verify
reference points, a dense grid and extrapolation against the frozen Phase 3
baseline. Default model construction must no longer load the legacy dataset or
any MALDIquant object. Preserve the original dataset for later cleanup.

## 2026-11-25 — D013: native measured spectra and peak detection

readSingleSpect returns a validated numeric moleculaRSpectrum with mz/intensity
vectors. Its default header=TRUE preserves the old reader's first-row handling;
header=FALSE permits explicitly headerless input. Native profile masses must be
positive and strictly increasing; intensities must be finite and non-negative.
estimateFwhm accepts these spectra, numeric vectors, lists/data frames, selected
Cardinal profile spectra, and native precomputed mz/fwhm tables. Existing legacy
input dispatch remains available.

Preserve the two half-height linear interpolations and the existing loess and
SuperSmoother curve fitting. Explicit peakIndices isolate width equivalence.
For automatic native peak detection use Cardinal peakPick(method="diff") by
default, with an explicit peakMethod option. This replaces MALDIquant's
SuperSmoother detector for new native inputs, not its curve-fitting method.
Report that choice and quantify peak-set, width-curve and downstream differences
on synthetic and bundled real profiles. Never assume the pickers are equivalent.
Reject known-centroided Cardinal inputs unless widths are supplied separately;
unknown status is not evidence of profile data. Reject queued processing.
Discard unbounded/invalid calculated widths with an explicit warning, record
counts and selected spectra/peaks, and require at least five distinct valid
width samples for fitting. No fallback to an approximate model after failure.

## 2026-11-25 — D014: native normalization and processing state

Keep the public normalization methods and division-only legacy formulas.
Cardinal's default TIC/RMS scale must not be inherited silently. Use a scalar
factor pass and a custom native addProcessing worker, then Cardinal::process
with outfile to stream double-precision output into a new imzML bundle.
Processing without outfile can materialize the entire result and is unsuitable.
Refuse existing output bundles/intermediate binaries and never overwrite source
files. Return completed native data, recorded factors in pixelData, and Cardinal
processing history. Pre-existing queues must be processed explicitly first.

Empty/all-zero acquired spectra remain zero with factor one. Undefined factors
for nonzero spectra are errors rather than NaN/Inf. RMS uses a scaled equivalent
formula to avoid intermediate overflow. Internal standards use the nearest
measured peak within inclusive absolute tolerance, with deterministic lower-mass
ties; missing standards use the median positive observed standard. A measured
zero standard in a nonzero spectrum is an error. Do not mix runs when estimating
global standard/reference factors. Retain legacy dispatch unchanged.

## 2026-11-25 — D015: aligned median fold-change semantics

Require an explicitly aligned MSImagingExperiment for native medianFoldChange;
do not align arrays silently. Reference mean/median/sum is calculated feature by
feature in bounded blocks. Default zeroAsMissing=TRUE interprets shared-axis zeros
as absent centroid peaks, matching legacy mergeMassPeaks(ignore.na=TRUE) on
positive observed peaks. Set zeroAsMissing=FALSE to reproduce legacy lists that
explicitly store every aligned feature, including zeros. This representation
ambiguity cannot be inferred from intensities alone and must be documented.
Reference-zero features contain no signal and are excluded from ratios; invalid
nonzero-spectrum median factors are errors. Use an explicit featureChunkSize or
Cardinal's configured byte budget, falling back to a documented 16 MiB target
for dense feature-block workspace (at least one feature row).

## 2026-11-25 — D016: feature-frequency filtering

Require aligned, known-centroided data with a completed processing queue.
Recompute count/freq from finite non-negative intensities: one positive value
per acquired pixel contributes to its feature row. Keep freq >= minFreq,
including equality, following the legacy code rather than its old <= prose.
Retain separate shared feature rows even when their masses coincide. Stored
zero values are absent for frequency purposes; legacy sparse stored-entry counts
could include them. Test and document that ambiguity explicitly. Never perform
implicit alignment for arrays. Preserve metadata, empty feature results, and
processing provenance without moving the spatial-analysis boundary.

## 2026-11-25 — D017: user-authorized Cardinal alternatives

The user explicitly clarified that legacy normalization and peak-picking
specifics need not be retained where reasonable Cardinal alternatives exist.
This supersedes D014's division-only scaling, missing-standard median imputation
and zero-standard error requirements for native inputs. D013's Cardinal picker
remains the native default. Legacy input adapters may remain temporarily without
constraining the new native path.

Use Cardinal's actual exported matter rescale_sum/rescale_rms/rescale_ref
implementations inside a Cardinal processing worker. Default scale follows
Cardinal: the maximum spectrum length/shared feature count for TIC/RMS, and one
for reference normalization. Expose scale=1 when division-only output is wanted.
Guard empty spectra (Cardinal RMS currently errors there), reject non-finite
input/factors, and preserve acquired zero pixels. For IS, retain an explicit
absolute matching tolerance as a safeguard against normalizing to an unrelated
peak. Missing or zero references yield zero spectra, following Cardinal's
zero-reference policy, rather than legacy median imputation. Reference axes must
be sorted; ties follow the installed Cardinal implementation. Quantify these
intentional changes against the frozen legacy fixtures and direct Cardinal.

Median and median fold-change have no equivalent in the installed Cardinal
normalization methods and remain custom native processing workers. Their
documented feature/zero handling still follows D015. Preserve half-height width
calculations and default instrument calibrations; changing peak selection is
explicit and tested, not a claim of identical measured-width fits.

## 2026-11-25 — D018: robust native output and isolated worker startup

The initial Cardinal process(outfile=...) prototype worked on tiny inputs but
failed while recursively combining backed results on a 2,000-spectrum real
subset in this installation. process() without outfile returns resident results.
Replace that output mechanism with a double-precision matter_list/matter_mat
destination inside the native Cardinal object. Write one normalized spectrum at
a time, retain original m/z backing, and record completed processing and factors
through exported accessors. This supersedes D014's imzML-bundle output plan;
outfile now names a new intensity backing file, not an imzML export. Existing
paths are refused; partial new files are removed on failure. Persistent objects
require both their new intensity file and original m/z sources to remain present.
The algorithms and scaling remain the approved Cardinal/matter alternatives.

Snow startup also requires the isolated project library to be visible before
workers can load their dependencies. Expose the parent's .libPaths() through
R_LIBS during internally owned startup only, restoring the original environment
afterward. Test caller-owned backend lifecycle and scalar-factor parallel
equivalence; the file write pass remains serial and bounded by one spectrum.

## 2026-11-25 — D019: distinguish profile and reduced centroided evidence

The user clarified that the supplied imzML data are reduced/shrunk centroided
data and unsuitable for picking or estimating widths. Automatic picker and
measured-width evaluation use only the separate bundled
pos-XIII-82492-singleSpectrum.tsv profile, with input checksum recorded.
The real imzML pair is used only after fitting, for extraction/map sensitivity
and file-backed normalization checks. Those results describe the provided
reduced feature set, not an original complete spectral acquisition. Synthetic
profile imzML fixtures test native adapters independently. Reject known-centroided
and unknown-status Cardinal inputs for measured-width estimation; no assumption
of profile data is made from the processed/continuous file-layout label.

## 2026-11-25 — D020: record counts versus typed byte budgets

The installed Cardinal settings distinguish a plain chunk-size number (records)
from a named byte size such as c(MB=2), returned as size_bytes in actual bytes.
Use only a typed byte setting for feature-block workspace, otherwise the 16 MiB
fallback. The batch pixel helper now also distinguishes typed bytes from counts,
estimating pixels conservatively from the longest input spectrum's double
mass/intensity vectors. Explicit pixel chunkSize continues to override settings.
This corrects the old interpretation of a byte budget as a pixel count. Defaults
with NA and ordinary numeric record counts keep their existing behavior.

## 2026-11-25 — D021: one native Shiny session per analysis tab

Replace the two duplicated app servers with a shared module used by upload and
example tabs. Each module owns one native Cardinal MSI object, model, tissue
window, run/ROI selection, processing snapshot and last-request ion cache.
Never assign datasets or analysis results into the global environment. Copy
paired uploads and optional profile/annotation files into unique owned temporary
directories; derived intensity files live there as well. Retire old references
and cache entries before deleting replaced derivatives, and verify ownership
and resolved path boundaries before recursive cleanup. Closing a session removes
only its own temporary files, never packaged examples or original upload paths.

## 2026-11-25 — D022: measured profiles, theoretical masses and input scope

Support only known-centroided two-dimensional MSI in the apps. Profile or
unknown-status MSI is rejected with instructions for explicit external Cardinal
preprocessing; no app peak picking or width estimation is performed on imzML.
Measured FWHM uses a separately uploaded numeric profile TSV (header choice and
Cardinal picker/SNR shown explicitly); otherwise use the preserved instrument
models. Require one run and allow an explicit rectangular ROI. Derive the tissue
window from every acquired pixel in that selection, retaining zeros and holes.
Optional pixel spacing resolves small/irregular grid ambiguity without physical
unit conversion. Theoretical m/z values are never snapped to a measured/shared
axis. Validate centres against the selected data's supported range by streaming
m/z-only summaries for arrays; never construct a global spectral mass axis.

## 2026-11-25 — D023: explicit preprocessing and current results

Offer no normalization by default, plus native TIC/RMS/median/reference methods.
Every initialization rereads the owned input, then applies the selected settings
once; normalization is never stacked accidentally. A changed run, ROI, profile,
model or preprocessing setting marks the session unready, clears results and
invalidates extraction cache until reinitialized. Query/statistical changes
clear results; presentation changes only redraw existing results. Compute maps
in action handlers, never renderPlot. Keep progress stages visible. Calculations
remain synchronous in each R worker; caching and batched extraction avoid
unnecessary rereads but do not promise asynchronous multi-session scheduling.

## 2026-11-25 — D024: native cropped example and lipid grouping

Generate a small 32-by-32 coordinate crop from the preserved reduced centroided
example as a float64 native imzML pair, plus plain annotation/lipid metadata.
The one-time generator can use legacy classes; neither app loads those classes
or the legacy dataset at runtime. Use default FTICR calibration explicitly and
label the crop reduced, not a profile or complete biological acquisition. Retain
SwissLipids identifiers and all supported adduct metadata. Class, ion-milieu and
saturation views select database rows/adducts before native batch extraction;
keep the existing (lyso)GPL class definition. Preserve separate lipid annotations
at repeated masses. Custom mass-list CPPMs deduplicate masses as the old app did.
Optional per-analyte z-score/range standardization calls the existing function;
reject constant/insufficient groups rather than silently changing that formula.

## 2026-11-25 — D025: reproducible maps and self-contained downloads

Keep probMap and its statistical defaults unchanged; expose automatic bandwidth
or a supplied fixed value, with seed 1 as an explicit reproducible UI default.
Display the selected aggregation honestly: a Gaussian-weighted analyte image is
not labeled as an unweighted summed ion image. Downloads contain point values,
lipid/confirmation metadata, map results, model/settings and source filenames;
they do not serialize a live Cardinal object or temporary dataset paths. Export
CSV, RDS and PNG from the current result only. Capture scientific warnings for
display. Record and test intentional model/ROI/preprocessing differences rather
than claiming equivalence to the old app's nearest-feature snapping or globals.

For the separate uploaded profile, fit all valid widths selected by the chosen
Cardinal picker/SNR, without random peak subsampling. This is bounded to one
profile and makes repeated initialization reproducible. The map seed controls
the existing CSR calculation independently. The packaged full SwissLipids species
metadata are also exported to a plain RDS asset, so Main can retain its default
database without loading the legacy spectral bundle.
## 2026-12-02 — D026: Phase 6 public utilities and native-only runtime

The user requests preserving useful utilities as public APIs, including use
outside probabilistic mapping. Retain all existing exports. Migrate focusPlot,
superimposeNoise, recreateExData and .shrinkData to native Cardinal inputs;
provide the discoverable shrinkData name and export/document simulatespp.
Keep createSparseMat/sparseIntensityMatrix as explicit numerical interchange
utilities for already aligned data, never an automatic analysis backend.
readCentrData becomes a native readMsi alias. Remove the temporary spectral
backends and unused internal searchLipid, not the public lipid table utilities.
Frozen legacy sources and numerical fixtures remain immutable in Git/tests.
Ordinary tests consume saved numerical references without loading MALDIquant.

## 2026-12-02 — D027: utility mass selection, noise and derived storage

focusPlot reads one explicitly selected spectrum and keeps each mass paired
with its width/color when sorting. Numeric profiles are also accepted. It uses
base graphics with the unchanged Gaussian formula and inclusive focus limits.
shrinkData retains every measured observation inside inclusive three-sigma
windows (about 1.274 FWHM), replacing a nearest-peak match within one FWHM.
Arrays remain unaligned. This intentional
selection change follows the existing direct-extraction definition.

superimposeNoise supports both Cardinal representations without alignment.
The reference distribution for each target is its summed per-pixel signal in
the requested FWHM/searchFactor interval, including acquired zeros. Gaussian,
Poisson and spike distributions retain their established formulas. Add the
sampled signal at the exact theoretical mass (or the explicitly offset
interference mass), updating an exact match or inserting a new observation.
This replaces a nearest-global-bin dependency; it is an explicit simulation
definition, not a claim of identical output on arbitrary legacy axes. Provide
a seed, validate inputs, retain zero pixels, and record the settings.

Derived spectra are written one spectrum at a time to new double-precision
mass/intensity backing files and returned as MSImagingArrays. Pixel, run,
experiment and general metadata are retained; feature-level metadata from a
shared input are retained separately in provenance because changed per-pixel
axes no longer have shared feature rows. Extra spectral measurement arrays
cannot be transformed generically and are rejected explicitly. Never overwrite
inputs or an existing output. Persistent objects require their backing files.
recreateExData exports a portable native pair plus metadata/model files rather
than a serialized object referencing a temporary or external source path.

## 2026-12-02 — D028: examples, independent references and release checks

Use the existing native cropped example through a public readExampleData helper;
preserve the numeric FTICR calibration independently. Retire the runtime legacy
RData bundle only after recording its numerical calibration/reference evidence.
Historical source/fixtures remain in Git and tests/fixtures/legacy. Rebuild the
active walkthrough from native APIs, keep historical walkthroughs outside the
package build, regenerate all public help and NAMESPACE, and prune dependencies
only after native utility tests pass. Validate a built archive with a library
that contains neither MALDIquant nor MALDIquantForeign, including its tests,
examples and vignette. This does not establish Phase 7 scale/platform acceptance.

## 2026-12-02 — D029: installed Snow workers and native library identity

Native-only archive checks exposed missing internal helper resolution in
Cardinal/matter-serialized workers, masked by the development installation.
Qualify helper/weight lookups in the batch and factor workers through the
moleculaR namespace. The mathematical operations are unchanged. During owned
worker startup, also disable renv autoactivation so a project profile cannot
replace the caller's validated library paths; restore both caller environment
variables afterward. The installed test harness exposes its actual temporary
check library to caller-started workers. Keep backend lifecycle tests and run
fresh installed-package Snow extraction/normalization before final checks.

## 2026-12-02 — D030: readable source ownership after native migration

The user requests applying function-oriented organization and readable,
well-commented style throughout the code base. Put each independent public
entry point in its own named source file, with its directly related private
helpers and short S3 methods. Retain only genuinely shared access, validation,
storage, processing and parallel helpers in common modules. Keep documented
public compatibility aliases and every existing export/signature.

Inline the obsolete private dispatch layers for normalization, filtering,
single-analyte extraction and measured FWHM into their public owners. Keep
the batch engine/shared batch coordinator because multiple public operations
use them. Split the mixed constructor, plotting, utility, simulation and Shiny
containers by responsibility. Preserve numerical operation order, random draws,
file backing, cache behavior, error policies and all frozen reference artifacts.

Use a parsed-expression audit against f62b87a, explicitly accounting for the
documented wrapper inlining and private helper renames. Apply consistent R
formatting, expand compressed control flow, remove obsolete commented code,
and explain scientific/storage/state transitions without narrating every line.
Regenerate Collate/help/NAMESPACE and run the complete scientific regression
suite and native-only built-package/vignette checks. This is a source clarity
refactor, not a new scientific method or Phase 7 scalability claim.

## 2026-12-02 -- D031: shared-axis ROI spectrum aggregation

Add the requested public aggregateSpectrum utility, restricted to native
MSImagingExperiment input. This agrees with the existing explicit shared-axis
requirements of filterPeaks/createSparseMat. Reject MSImagingArrays with a
request to bin/align through Cardinal into an MSImagingExperiment first. Never
infer correspondence, bin, interpolate, normalize or peak-pick implicitly.

Select acquired pixel centres using an optional spatstat owin, exact x/y pairs
and an expression evaluated in Cardinal pixelData, intersecting all supplied
restrictions. Coordinate pairs must be finite, unique and acquired; retain
acquisition order and count each pixel once. Missing/invalid logical selection
and empty selections are errors. Require one selected run; retain the shared
two-dimensional validation used by existing utilities. Queued processing must
be completed explicitly. Both centroided and profile experiments are valid.

Return numeric mz/intensity vectors with selection/method/pixel-count/run and
centroid-status metadata. Keep shared feature order, including duplicate masses.
Mean divides by all selected acquired pixels, including zero signal. Sum and
max operate on those same features/pixels. Reject non-finite/negative selected
signal before summarization and reject non-finite output. Unselected signal
does not enter the calculation. Empty feature axes are errors.

Read bounded feature blocks through Cardinal and use Cardinal/matter row
statistics serially on each validated block, without converting the complete
dataset. Expose featureChunkSize using the established byte-budget helper.
Memory includes one feature block, the output mass/intensity vectors and small
pixel-selection metadata; one feature across all selected pixels is the lower
bound. Preserve input data, metadata, backing files and random state.

Let the shared feature-block helper accept the selected pixel count, retaining
its original default for existing callers. Read feature/pixel blocks directly
from x; avoid a whole selected-matrix copy for resident input as well as file-
backed input. Pin the earlier readability audit to its completed cb85315 snapshot
so intentional later features do not broaden its historical equivalence rules.

Keep focusPlot's existing single-pixel behavior and positional arguments. Add
named-only ROI/coordinate/pixelData selection and aggregation options after ...;
delegate explicit aggregation to the public utility. Reject simultaneous pixel
and aggregation requests. Use returned centroid metadata for default stick/line
plotting, carry summary metadata in the plotted result, and preserve explicit
type overrides. A standalone aggregate remains usable outside probability maps.
Existing public formal arguments/defaults and frozen references are preserved;
record the intentional new export/formals separately from the Phase 6 contract.

## 2026-12-02 -- D032: December 2026 SwissLipids snapshot and explicit CPPMs

The user requests a new bundled default from data-external/lipids.tsv, retaining
the September 2020 snapshot, explaining the filters in loadSwissDB and restoring
explicit sldb/CPPM examples. Treat December 2026 as the user-provided download
snapshot date; identify the source with its checksum rather than asserting an
unverified provider release date. Keep the 2020 TSV, frozen example lipid RDSs,
calibration, annotations, native spectra and scientific fixtures unchanged.

Preserve the Species/nonempty-abbreviation policy. Species is the lipid sum-
composition level appropriate for precursor-mass candidates; it does not prove
class or detailed structural identity. The abbreviation filter supports metadata
parsing and is not chemical validation. Retain all original columns and aliases.

The raw download is 687,497,215 bytes, with trailing whitespace in two adduct
headers, 779,257 nonempty records (including 1,292 with unspecified Level) and
one invalid UTF-8 isomeric record. A text
connection that decodes the complete file can truncate at that discarded record.
Read bounded raw-line chunks, select by Level/Abbreviation before decoding or
parsing retained records, trim header names, reject duplicate canonical headers
and invalid retained UTF-8, and report filter counts. No guessed re-encoding or
silent truncation. No complete 600+ MB table needs to be resident in R.

The selection contains 10,347 Species records, with 28 empty abbreviations,
retaining 10,319. Multiple abbreviation aliases occur; parse the first alias
for grouping/carbon/double-bond fields, retaining the complete original value.
Require a valid shared composition across aliases rather than silently dropping
or mislabelling rows. Inspection shows the same 10,319 IDs, abbreviations and
four search-adduct masses as the 2020 TSV. Its existing class parser produces
`BMP(x:x) | LBPA` for 380 BMP/LBPA alias rows. Correct the canonical group to
`BMP(x:x)` while retaining the complete abbreviation; explicitly report this
derived-metadata correction. Preserve every other 2020 derived value and retain
the old TSV/cached metadata unchanged for historical reproduction.

Make path = NULL load the dated bundled filtered TSV. Explicit paths continue
to accept raw or filtered TSVs. Recompute the three derived columns idempotently
so saved prepared tables can be reloaded without duplicate columns. Record
import counts/source basename as a documented data-frame attribute and save
source/output checksums, level counts and old/new differences beside the new
snapshot. The prepared result is the only new database table shipped.

Use the loader for current defaults in readExampleData, recreateExData and both
Shiny sources; preserve historical cached tables solely as reference artifacts.
Keep initLipidSearch consistent with the loader's canonical lipidGroup values.
Record the database metadata alongside example provenance. Database changes may
change lipid candidates/CPPM membership; quantify these differences explicitly.
Do not alter extraction rules, mapping statistics, normalization or tolerances.

Restore runnable class/adduct/saturation CPPM examples, explicit sldb loading,
optional per-analyte standardization and duplicate-mass policy in current docs.
Keep archived .orig/old versions as historical references and regenerate active
walkthrough outputs. Validate the new table, 2020 compatibility, raw import,
default/custom loaders, Shiny/example defaults, native extraction/mapping,
installed examples and the built walkthrough on Windows. Cross-platform and
Phase 7 scale work remain deferred.

## 2026-12-02 -- D033: full-acquisition Phase 7 validation on Windows

The user authorizes Phase 7 with data-external/20261030_ZT-0057_neg_met.imzML
and confirms a full centroided negative-ion timsTOF acquisition. The pair has
316,783 pixels and 285,355,077 centroid peaks; XML/binary sizes are 748,961,160
and 2,282,840,632 bytes. Preflight verified UUID/SHA-1, nonempty spectra, unique
coordinates, file-backed import and bounded independent numeric checks.

Benchmark unchanged scientific code in fresh R processes. Select observed mass
targets reproducibly from dispersed spectra, without assigning chemical IDs.
Use the explicit timsTOF constant-resolving-power model (nominal 40,000); this
is a technical benchmark assumption, not measured acquisition calibration.
Keep the inclusive three-sigma rule, Gaussian weights, spatial domain and map
statistics unchanged. Compare repeated singles, batch, cache reuse, increasing
pixel/target counts, explicit chunk sizes and Windows Snow workers. Validate
numeric outputs against the same full-data reference and an independent bounded
analytic calculation; preserve all frozen legacy fixtures and historical reports.

Measure elapsed time, process peak memory, sampled parent-plus-worker memory,
and available I/O counters. Separate import/extraction and worker startup costs.
Use repeated principal comparisons and report uncontrolled filesystem cache and
background load. Distinguish process logical I/O from system physical disk I/O;
neither gives an uncontaminated cold-cache storage measurement. Avoid clearing
the OS cache or changing machine configuration. Retain large artifacts locally.

Exercise the actual large-upload Shiny initialization, extraction, seeded MPM/
CPPM, display and download helpers, checking direct-API equivalence, file backing
and source immutability. Measure normalization separately if resources permit.
Headless module/helper checks do not establish browser responsiveness or HTTP
upload limits. Inspect the preserved legacy representation on bounded subsets
for a measured memory comparison; do not force an unsafe global full-data mass
axis or claim an unmeasured legacy speedup. Profile preprocessing and measured
peak widths require different inputs. Cross-platform checks remain explicitly
deferred. Report Windows evidence, settings and remaining limits honestly.

## 2026-12-02 -- D034: image titles outside reversed-coordinate data regions

Visual inspection of the full-acquisition Shiny PNG found its MPM title drawn
over a lower tissue core. plotImg reverses the y axis for MSI, while plot.im
places its title through a coordinate-dependent window overlay. Draw an explicit
title in the normal graphics margin after the image instead. Keep public
arguments, image coordinates/values, palette, masks and mapping statistics
unchanged. Preserve title styles and suppress margin titles for added images,
annotation-disabled plots and do.plot = FALSE. Correct plotting documentation
to describe the existing display range (0,10], without changing that range.
Verify real exported maps and existing plotting regressions. Extraction timings
precede this display-only fix.

## 2026-12-03 -- D035: fixed default bandwidth with explicit automatic selection

The user proposes a fixed 2.25 default after observing automatic bandwidths near
2 to 2.5 across acquisitions, and authorizes a bounded comparison and adoption
when supported. Five real-data patterns from the bundled example and two
bounded Phase 7 timsTOF crops select 2.2 to 2.4. Relative to fixed 2.25, hotspot
Dice is 0.957 to 0.996 and coldspot Dice 0.977 to 0.998. Synthetic small/sparse
structures select 3.0 and have hotspot Dice near 0.84 to 0.85. Adopt 2.25 as an
empirical starting point and retain explicit automatic selection; do not claim
identical classifications or universal optimality. Nearby fixed choices can
also change thresholded masks substantially. Record the full comparison and
its limitations in bandwidth-default.md and the accompanying CSV/environment.

Set probMap's bw default to 2.25 and Shiny's initial selection to Fixed/2.25.
Use bw = "auto" for the historical candidate search. Preserve numeric-vector
selection, explicit bwMethod calls with omitted bw, and the precedence of an
explicit scalar over bwMethod. Validate bandwidth inputs before CSR generation.
Keep numeric-bandwidth scientific algorithms and frozen fixtures unchanged.
Document coordinate units, physical pixel-size implications, the scientific
behavior change, and the call that recovers the former default. Existing
Phase 7 timings used explicit bw = 2 and are not rerun or relabelled.

## 2026-12-03 -- D036: viridis plotting defaults with visible significance contours

The user requests viridis instead of inferno throughout current result
visualizations, conditional on retaining visible hotspot/coldspot contours.
Change the shared plotImg and plotAnalyte defaults to viridis so MPMs, CPPMs,
density/ion images, point plots and Shiny views/PNG exports inherit one palette.
Keep explicit colourPal choices, including inferno, available. Retain the red
hotspot and blue coldspot dashed contours with the existing wider white
underlay; verify them visually on both dark and bright viridis regions and on
saved full-acquisition MPM/CPPM results. Make legend colors follow the caller's
contour colors rather than hard-coded red/blue. This is a presentation change:
do not recompute or alter map values, masks, coordinates or display scaling.
Preserve frozen API/scientific fixtures and historical figures/reports; document
the intentional palette-default exceptions in the current API regression.

The preview also exposes a pre-existing error in the default detailed view:
recursive calls pass obj instead of the plotting method's x argument. Correct
those six calls and add a real default-view rendering regression so all current
views can use the palette. Preserve view content and caller-supplied arguments.

## 2026-12-03 -- D037: MPM contour legend below the plotting area

The user reports the hotspot/coldspot legend touching or overlapping MPM images
and requests the shorter labels Hotspot and Coldspot. Place the contour legend
in the bottom plot margin with a fixed physical gap below the plot region,
instead of anchoring it inside the plot's bottom edge. Use graphics coordinate
conversion so reversed MSI axes, aspect ratios and detailed panels do not
reverse the offset or change its physical size. Retain the contour colors and
visibility treatment, and check both standalone and detailed views. This is a
legend presentation change; map values, masks and spatial coordinates stay
unchanged.

## 2026-12-03 -- D038: public MPM and CPPM convenience workflows

The user authorizes implementing MPM and CPPM after the nine-case local
feasibility comparison, and explicitly requests standardization and duplicate
removal enabled by default for CPPM. Name the removal option deduplicate to
make its direction clear. MPM predicts a single target width from a supplied
FWHM model, calls searchAnalyte, then probMap. CPPM calls batchAnalyteSearch
for target masses, or batchLipidSearch for an explicitly supplied database,
then filterDuplicates, transformIntensity and probMap. Require exactly one
query mode for CPPM. Do not select or load a whole lipid database implicitly.

CPPM defaults to standardize = TRUE and deduplicate = TRUE. Deduplication
keeps the first detected annotation for each exact mass and precedes analyte-
wise z-score transformation and the existing positive range scaling. Document
these scientific choices, the loss of repeated annotation labels, and how to
recover untransformed/duplicate-preserving mapping. Reject constant/singleton
analyte signals when standardization is requested rather than silently dropping
them. Keep Shiny's existing orchestration and options unchanged in this stage.

Return the existing molProbMap object, with its analyzed point pattern in
sppMoi, and preserve the original extraction/mapping functions. Forward only
explicit mapping arguments through ... so probMap retains its default fixed
bandwidth and bwMethod-only automatic selection. Retain spatial-domain and
mass-window rules, batch/cache/backend lifecycle, metadata and seed behavior.
Report empty extraction with a clear error before calling probMap. Use readable
cat signposts for the internal steps, controlled by verbose, and document the
complete workflow in help, examples and the walkthrough. Preserve frozen
scientific/API fixtures and test numerical equality with explicit workflows.

## 2026-12-03 -- D039: FWHM-based array diagnostics and spatial IS factor filling

The user authorizes temporary Cardinal binning inside array spectrum diagnostics
and requires its resolution to come from the supplied FWHM model. Add explicit
model, bins-per-FWHM, resolution/unit override and mass-range options. Default
to four bins per FWHM using the smallest predicted relative width over the
requested range (1,025 probe masses plus available model knots); default units
are ppm. This is a conservative diagnostic grid, not a recalibration or profile
reconstruction. Extend the final bin centre to cover an incomplete grid step;
record the requested and actual grid ranges and retain native half-bin matching.
Retain aligned feature rows unchanged. Select pixels before
creating the temporary lazy bin view. focusPlot derives omitted widths from a
supplied model and limits array aggregation to its displayed mass range. When
only target widths are supplied, use their local linear FWHM interpolation.
Keep original arrays, backing files and MPM/CPPM extraction unchanged.

The user explicitly requests nearest-valid-pixel filling of missing IS factors.
The preserved main/legacy/frozen implementations actually use a median fill;
the current request is authoritative and supersedes D017's zero-fill policy.
First compute observed factors, then fill missing/nonpositive IS factors for
nonzero spectra from the nearest originally observed positive factor in the
same run, using Euclidean x/y distance. Resolve equal-distance ties by original
input pixel order. Do not propagate imputed donors or borrow across runs.
An affected run with no valid donor fails before writing output. Empty/zero
spectra remain unchanged. Apply the completed factor vector in the write pass,
and record raw/applied factors, imputation flags and source pixel indices.
Retain sorted-axis mass matching and the explicit absolute IS tolerance.
Preserve frozen fixtures and historical reports; test the changed policy
against independent spatial-neighbour and binning calculations.

## 2026-12-03 -- D040: provisional half-FWHM diagnostic bin spacing

The user proposes FWHM/2 after distinguishing spectral peak width from mass
accuracy and questioning the unvalidated factor of four. Set binsPerFwhm = 2
in aggregateSpectrum and focusPlot. This is a provisional diagnostic setting,
not an empirically established optimum or an estimate of centroid mass error.
Retain the scalar grid rule: sample the model across the requested range and
divide its smallest predicted FWHM in the selected units by binsPerFwhm.
With the default ppm units, the grid therefore has half-FWHM spacing at the
narrowest modeled relative width; other modeled widths can span more bins.
Native sum-bin tolerance is half the spacing (one quarter of that FWHM on
either side of a centre). Explicit binsPerFwhm and binResolution overrides
remain available. Preserve D039 and its validation reports as historical
records. Test both the new default and explicit quarter-FWHM aggregation.

## 2026-12-04 -- D041: explicit FWHM binning for loaded Cardinal datasets

Expose binByFwhm for MSImagingArrays and MSImagingExperiment. Reuse D040's
scalar resolution rule and default binsPerFwhm = 2, ppm units and native sum
aggregation. Explicit binning also replaces an experiment's existing feature
grid; this can change subsequent extraction results. Keep diagnostic aggregation
behavior unchanged, including its preservation of aligned experiment features.
Support explicit resolution, units, range and sum/mean/max/min aggregation.
Return a lazy shared-axis Cardinal dataset with pixel metadata and binning
provenance in S4Vectors::metadata(result)$moleculaRBinning. Validate original
spectra one at a time, require completed processing, and leave source files
unchanged. Retain the provisional interpretation, half-spacing native tolerance,
probe/knots sampling and terminal-centre coverage described in D039/D040.
No automatic preprocessing or spatial analysis changes are introduced.

## 2026-12-04 -- D042: optional full validation for FWHM binning

The user requests closer adherence to Cardinal's implementation after review of
binByFwhm's full spectral scan. Default validate = FALSE delegates data handling
to Cardinal without the wrapper's full original-spectrum checks or redundant
validObject call. Retain the FWHM/grid checks and explicit completed-processing
requirement. With massRange supplied, the wrapper reads no original masses or
intensities; otherwise it reads only mass axes to find the full range, reading a
shared experiment axis once. validate = TRUE opts into finite positive masses,
finite non-negative intensities and matching vector lengths, one spectrum at a
time. Negative intensities are no longer rejected by default in this wrapper.
Cardinal still constructs and accesses the bin view using its own rules.
Keep aggregateSpectrum's strict validation enabled explicitly, since its
non-negative spectral summaries retain their documented diagnostic policy.
Preserve D040's grid resolution, endpoint coverage and binning metadata.
