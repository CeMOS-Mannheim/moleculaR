# Phase 7: Windows validation on a full timsTOF acquisition

## Scope and input

This phase evaluates the unchanged Cardinal-native runtime at source commit
`2f490eb` on the user-supplied full centroided negative-ion timsTOF acquisition
`20261030_ZT-0057_neg_met.imzML`. Cross-platform checks remain deferred at the
user's request. Scientific extraction and probability-mapping rules are preserved.
This report distinguishes extraction performance from spatial analysis and GUI
integration. A display-only correction found during validation is described below.

| Input property | Verified value |
|---|---:|
| Acquired pixels, one run | 316,783 |
| Centroid peaks | 285,355,077 |
| Peaks per pixel, minimum / median / maximum | 161 / 866 / 4,278 |
| XML bytes | 748,961,160 |
| Binary bytes | 2,282,840,632 |
| Empty spectra / duplicate pixel coordinates | 0 / 0 |
| Native object bytes, excluding external payload | 92,530,256 |
| Measured full-data mass range | 50.000038–1050.005005 |

The binary UUID and declared SHA-1 match. Full extraction validates finite
positive masses and finite nonnegative intensities in every spectrum. The input
is processed imzML with individual mass axes; Cardinal returns file-backed
`MSImagingArrays` with `matter_list` mass and intensity arrays. No alignment,
global feature matrix, peak picking or resampling is performed. The observed
coordinate ranges are x = 565–3352 and y = 531–1903; not every coordinate in
that rectangle was acquired. Spatial checks use unit pixel spacing and retain
the complete acquired tissue domain, including pixels without target signal.

The Windows machine has an AMD Ryzen 5 220, 12 logical CPUs and approximately
29.7 GiB of OS-visible RAM. R is 4.6.1, Cardinal 3.14.0, matter 2.14.0 and
BiocParallel 1.46.0. `phase7-environment.txt` records the software/machine snapshot;
`phase7-dataset.txt` records import metadata. The raw pair remains outside Git
and outside the package.

## Measurement protocol

`benchmark-phase7.R` launches each configuration in a fresh R process. It saves
validated results locally and can resume completed runs. The input stamp,
installed namespace checksum and protocol identify that local result set.
An initial profiling trial and interrupted harness trials are excluded from the
reported measurements. Timed runs have no allocation profiler. The observer
sleeps between samples rather than continuously polling ready output streams.

The deterministic panel in `phase7-targets.csv` comes from strong observed
centroids in 128 dispersed spectra. Eight principal targets span approximately
m/z 97–886; an extended panel has 64 targets. They are technical search targets,
not chemical identifications or externally confirmed annotations. Widths use
the explicit timsTOF model with nominal resolving power 40,000. This is a
benchmark assumption, not measured acquisition calibration.

Import and extraction are timed separately. The principal comparison measures
numeric extraction kernels and returns the same sparse pixel-by-target result;
window construction, point-pattern assembly and probability mapping are assessed
separately. Repeated singles use Cardinal's configured partitioning. Serial
batch default uses 20 outer blocks, at most 15,840 pixels each; explicit batch
chunk sizes are outer pixel limits. Cardinal can partition each block internally.
Snow timings include worker startup and shutdown.

The full eight-target reference agrees exactly with every repeated-single,
chunk, worker, cache and pixel-subset variant. The 64-target run agrees on all
eight common full-data targets; all 64 targets also pass an independent analytic
Gaussian calculation on 128 dispersed pixels. The largest analytic discrepancy
is 7.28e-12, with no changed scientific tolerance. All 19 measurements retain
file backing and produce no runtime warnings.

## Extraction results

The following configurations each have three fresh-process observations.

| Configuration, eight targets/all pixels | Median seconds | Range, seconds |
|---|---:|---:|
| Eight separate single searches | 252.03 | 242.02–252.34 |
| Serial batch, 8,192-pixel blocks | 55.28 | 52.73–57.34 |
| Serial batch, Cardinal default | 43.71 | 42.83–46.61 |
| Batch, 8,192-pixel blocks/four Snow workers | 32.36 | 30.00–49.00 |

Default serial batch is **5.77 times faster** than the repeated-single median;
four-worker batch is **7.79 times faster**. The separate 8,192-pixel serial
comparison gives 4.56 times. These are descriptive ratios for this target panel
and machine, with small repeat counts and uncontrolled background activity.
The variable four-worker range overlaps the serial default range; it does not
establish a universal parallel speedup.

Each principal result has 2,020,122 positive pixel/target pairs and occupies
24,243,008 bytes. At high detection density, sparse storage can exceed a dense
query table; the architectural saving is avoiding the complete spectral matrix.

Additional full-data chunk/worker observations:

| Outer pixels per block | Workers | Seconds |
|---:|---:|---:|
| 512 | 1 | 263.86 |
| 2,048 | 1 | 80.41 |
| 8,192 | 1 | 55.28, median of three |
| 15,840, Cardinal default | 1 | 43.71, median of three |
| 8,192 | 2 | 39.59 |
| 8,192 | 4 | 32.36, median of three |

Small blocks add substantial setup overhead. Increasing pixels from 25,000 to
100,000 to 316,783, at eight targets/8,192-pixel blocks, takes 4.38, 19.99 and
55.28 seconds respectively (the full-data value is a median). The subsets are
dispersed selections from the same full acquisition: every process first parses
the complete original XML. Their import peaks cannot establish memory scaling
for separately cropped input files.

At 64 targets, serial full-data extraction takes 135.63 seconds and returns
18,735,127 positive pairs in 224,823,288 bytes. Output size grows with retained
pixel/target detections. A repeated eight-target cache request takes 0.37 seconds;
this excludes its initial full extraction. Cache memory peaks include warmup.

Raw observations are in `phase7-benchmark.csv`; repeat summaries are in
`phase7-summary.csv`. Large matrices and sampling logs stay in ignored
`renv/local/phase7/`.

## Memory and I/O interpretation

Median OS-reported parent process peaks are 1.66 GB for repeated singles and
1.57 GB for serial batch. They include R/package loading, XML import, extraction
and numeric validation. Import is a substantial part of that peak; it is not an
incremental extraction allocation measurement. For 64 targets the parent peak
is 1.91 GB.

The median sampled process-tree peak is 2.39 GB with four Snow workers, versus
approximately 1.55 GB for default serial. The sampled extraction-phase sums are
approximately 2.39 GB and 0.93 GB respectively. Samples include the parent,
workers and child helpers; shared pages can be counted in multiple processes.
Sampling can miss short peaks. These sums are not proportional-set-size or
unique physical-RAM measurements. The separate observer adds background load;
its own memory is excluded. Worker CPU time is excluded from the CSV's
parent-only `extractionUserSeconds` column.

The CSV records physical-device read/write byte deltas for import/extraction.
These are whole-machine counters, including other applications and delayed
writes; they cannot be attributed exclusively to the R job. Filesystem caches
are uncontrolled and were warmed by prior reads. No cache flush, cold-cache
throughput or device-specific speedup is claimed. Algorithmically, repeated
single searches visit the spectral payload eight times, while a shared batch
visits it once; cache reuse avoids that spectral pass. Timing improvements
reflect both fewer reads and shared computation.

## Full Shiny and normalization workflows

`validate-phase7-workflows.R` uses the real Shiny module with the complete upload
pair, strict binary checks, unit pixel spacing, the explicit timsTOF model,
fixed bandwidth 2 and seed 1. No ROI or intensity standardization is applied.

| Measured operation | Seconds | Result |
|---|---:|---|
| Full-upload initialization | 43.92 | 316,783 pixels, file-backed |
| Single-target extraction and MPM | 264.32 | 314,529 detected points |
| Three-target extraction and CPPM | 285.03 | 945,305 detected points |
| Full-acquisition TIC normalization, scale 1 | 245.88 | 2,282,840,616 new backing bytes |

Both maps agree exactly with separately called public extraction/mapping APIs
for density, CSR, hotspot/coldspot images and masks. CSV row counts, portable RDS
contents, PNG output and all display views pass. The actual module render action,
plot-view reuse, stale-result invalidation, current SwissLipids loading and owned
upload cleanup also pass. The six portable exports occupy 156,099,618 bytes;
PDF view checks and title-layout previews remain separate local artifacts.

The entire Shiny validation process peaks at 4.16 GB. It includes reference
calculations, exports and repeated UI actions, beyond one interactive analysis.
The recorded helper times include both extraction and spatial mapping, and
exclude the independent reference runs and export checks. Spatial work on this
approximately 3.83-million-cell bounding grid is substantially slower than the
extraction kernel. No complete-workflow speedup over the legacy app is inferred.

spatstat emits its existing warnings when constructing significance point
patterns from all analyte points and a smaller hotspot/coldspot window. The
matching direct/Shiny outputs verify the intended exclusions. Messages and the
separate shiny newer-build startup notice are retained in `phase7-workflows.csv`.
Browser responsiveness, HTTP upload/proxy limits and cancellation were not tested.

The separate TIC process retains native arrays and file-backed intensities.
All 128 dispersed spectra checked against direct division agree exactly and sum
to one within 1e-12. Its process peak is 1.57 GB, including import. The output
holds double intensities; masses still refer to the original input. TIC sums the
supplied full centroided spectra, without reconstructing a raw profile signal.
Source SHA-256 checksums before and after the workflows agree for both files;
`phase7-input-checksums.csv` records the hashes and byte counts.

Visual inspection found an MPM title overlapping a lower tissue core. `plotImg`
now puts titles in the standard graphics margin while preserving coordinates,
palette, values, overlays, title styles, nonplotting mode and the invisible colour
map return. Existing display rescaling remains (0,10]; its help was corrected.
The saved full map renders correctly with the updated layout. This changes
presentation, without recomputing or altering densities/statistical masks.

## Bounded legacy representation comparison

A dispersed 25,000-pixel subset was reconstructed as a minimal MALDIquant 1.22.3
`MassPeaks` list with the same mass/intensity vectors and imaging coordinates.
Stored values were checked before measuring the objects.

| Representation, same 25,000 spectra | R object bytes |
|---|---:|
| Native file-backed arrays | 7,329,608 |
| Materialized legacy peak list | 584,233,768 |

The legacy object is approximately 79.7 times larger in this comparison. Native
object size excludes the external payload, which remains on disk; this is a
representation-footprint comparison, not a resident-RAM ratio. It excludes legacy
import, alignment, additional metadata and any global sparse matrix. A full-data
legacy pipeline was not run or assigned a hypothetical measured speedup. The
full 285-million-peak mass/intensity payload alone would require approximately
4.57 GB as two ordinary double vectors, before per-spectrum metadata or SNR.
`phase7-legacy-footprint.csv` records the measured values and scope flags.

## Recommended settings

Start with `memory = FALSE`, the native arrays representation and a shared
`batchAnalyteSearch()` for a mass panel. Cardinal's serial default is a practical
starting point here. Four Snow workers with `chunkSize = 8192` can improve
throughput on this machine when the additional memory and startup cost are
acceptable. More workers and other storage systems require fresh measurements.

```r
msData <- readMsi("data-external/20261030_ZT-0057_neg_met.imzML", memory = FALSE)
model <- useDefaultFwhm(modality = "timsTOF") # nominal; use measured resolution if available
window <- createSpatialWindow(as.data.frame(Cardinal::coord(msData)),
                              pixelSize = 1, plot = FALSE)
targets <- c(96.9692001342773, 157.077178955078, 237.091323852539)
patterns <- batchAnalyteSearch(msData, model, spwin = window, m = targets,
                              verbose = FALSE)
# Tested parallel alternative:
# patterns <- batchAnalyteSearch(msData, model, spwin = window, m = targets,
#                               numCores = 4, chunkSize = 8192, verbose = FALSE)
```

Keep the original imzML/ibd accessible while native objects refer to them. Reuse
a caller-owned cache for an unchanged query; it retains one request and does
not remove output-memory costs. Use a persistent new `outfile` for normalized
intensities that must survive the R session. Physical pixel size and FWHM should
come from the acquisition when making biological interpretations.

## Reproduction and limits

The final source regression suite passes 1,230 assertions across 73 tests with
zero failures, errors, test warnings or skips. The built source archive passes
`R CMD check --no-manual` with Status OK in the isolated native-only library,
including installed tests, examples and vignette rebuilding. MALDIquant and
MALDIquantForeign are unavailable there. The dependency-index connectivity
notice and newer-build startup notices are recorded separately from check/test
warning categories. `package-check.txt` contains the complete check report.

This completes the requested Windows large-acquisition validation. The measured
benefits are practical file-backed access, shared batch extraction and bounded
transient spectral storage. Large output tables, spatial maps and retained
results still consume memory and time. No broad migration-complete or other-
platform acceptance claim is made.

Use the validated project library and an installed current moleculaR checkout:

```text
Rscript --vanilla docs/Cardinal-migration/benchmark-phase7.R
Rscript --vanilla docs/Cardinal-migration/validate-phase7-workflows.R
```

For a fresh measurement after rebuilding the installed package, set
`MOLECULAR_PHASE7_DIR` to a new workspace folder, for example
`renv/local/phase7-new-run`, before both commands. The local manifest prevents
mixing inputs or installed namespaces. Each result directory retains its own
target panel/reference. The checked-in report describes the completed input
and engine above; a new run may legitimately differ in timing.

The optional `--legacy` flag on the workflow runner requires MALDIquant in a
development environment for a bounded representation-size comparison. The
native workflows and package do not require it. Original inputs, frozen
scientific fixtures and previous phase reports are preserved.

Large-acquisition evidence concerns individual-axis centroided arrays on Windows.
Profile peak picking, measured FWHM calibration, full-scale shared-axis alignment,
broader biological ground truth, browser/HTTP responsiveness and other platforms
require separate evidence. The existing small aligned/profile/legacy regression
tests remain relevant but do not establish large-scale performance for those
representations. Performance observations do not establish chemical identities
or change the scientific probability-mapping method.
