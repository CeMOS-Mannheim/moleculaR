# Fixed default bandwidth for probability mapping

## Decision and calling convention

Following the user's empirical observations and the bounded comparison below,
`probMap()` defaults to a fixed Gaussian bandwidth of **2.25**. Shiny starts in
Fixed mode at the same value. Automatic selection remains available on request.

```r
map <- probMap(pattern, seed = 1)                    # fixed 2.25
map <- probMap(pattern, bw = 2, seed = 1)            # another fixed value
map <- probMap(pattern, bw = "auto", seed = 1)       # historical automatic search
map <- probMap(pattern, bwMethod = "scott", seed = 1) # automatic Scott rule
map <- probMap(pattern, bw = seq(0.5, 10), seed = 1)  # historical candidate vector
```

An explicitly supplied `bwMethod` with omitted `bw` requests automatic
selection, preserving existing calls for either supported method. Explicit
numeric scalars take precedence over `bwMethod`, as before. Numeric candidate
vectors retain their existing interpretation. `spAutoCor` selects an elbow from
a Moran's I sensitivity curve; it is not a cross-validation procedure. The
former `probMap` help incorrectly described it as cross-validation.

Bandwidth is the Gaussian standard deviation in **spatial coordinate units**.
On a unit-spaced pixel grid, 2.25 means 2.25 pixels. The corresponding physical
smoothing scale depends on acquisition pixel size. Rescaling coordinates also
requires rescaling bandwidth. The package does not infer a physical bandwidth
from an acquisition's nominal pixel dimensions.

This changes scientific behavior for calls that previously omitted both `bw`
and `bwMethod`: densities and significance masks may change. The extraction,
CSR generation, hypothesis tests and p-value adjustment are unchanged for a
given numeric bandwidth and seed. The result's `bw` records the value used;
portable Shiny provenance continues to record it. Use `bw = "auto"` to recover
the previous default selection. Historical Phase 7 timings and maps used an
explicit `bw = 2` and remain unchanged.

## Bounded comparison

`benchmark-bandwidth.R --phase7` compares fixed 2, 2.25, 2.5 and historical
automatic selection on seven point patterns. Each configuration runs three
times with seed 1, giving 84 map evaluations. All cases use unit-grid
coordinates. These are five real-data patterns from two acquisitions plus two
controlled simulations, not seven independent datasets:

- The bundled 32-by-32 glioblastoma crop, queried at m/z 760.5851, 788.5447 and
  810.6. These numeric queries do not establish chemical identities.
- Two bounded timsTOF crops from the preserved Phase 7 single-target portable
  export (m/z 96.9692001342773). Left/right regions are split at the median x
  coordinate; each 128-by-128 bounding window is centred on its region's median
  x/y coordinates and intersected with the original tissue window. They retain
  7,949 and 15,898 detections, respectively. Cropping changes the analysis domain,
  so these results do not establish full-acquisition bandwidths or timings.
- A 64-by-64 synthetic image with background 1 and two Gaussian intensity
  structures of standard deviations 1.2 and 2.5 pixels, and a sparse version
  with 313 detected points. The generator is deterministic and recorded in the
  script; no biological ground truth is implied.

The table compares each automatic result with fixed 2.25. Dice is calculated
from the significant raster cells on the common tissue grid. A Dice of one
means identical masks; two empty masks are assigned one.

| Pattern | Automatic bw | Fixed 2.25 median, s | Automatic median, s | Hotspot Dice | Coldspot Dice |
|---|---:|---:|---:|---:|---:|
| Example 760.5851 | 2.3 | 0.03 | 0.50 | 0.957 | 0.998 |
| Example 788.5447 | 2.2 | 0.03 | 0.21 | 0.996 | 0.997 |
| Example 810.6 | 2.4 | 0.02 | 0.25 | 0.967 | 0.977 |
| timsTOF left crop | 2.4 | 0.24 | 1.30 | 0.986 | 0.987 |
| timsTOF right crop | 2.2 | 0.39 | 1.97 | 0.988 | 0.992 |
| Small structures | 3.0 | 0.06 | 0.43 | 0.848 | 1 (both empty) |
| Sparse structures | 3.0 | 0.03 | 0.30 | 0.843 | 1 (both empty) |

The five real-data analyte-density correlations exceed 0.9996, but the masks
are not identical. Across the nearby fixed choices, example 760.5851 has a
hotspot Dice of only 0.629 for 2 versus 2.25 (72 versus 157 significant raster
cells). Smooth changes in density can therefore cause substantial changes near
the significance threshold. For the sparse simulation, the normalized density
L1 difference between 2.25 and automatic 3.0 is 0.281, and hotspot cells increase
from 228 to 313. These cases warrant bandwidth sensitivity checks when small or
sparse structures drive interpretation.

The real-data fixed/default ratios are approximately 5 to 17 times faster on
these small domains. They describe mapping only, with the point patterns already
prepared, libraries loaded, and repeated runs in one process. Configurations
run in fixed order; filesystem caches and background load are uncontrolled.
Subsecond timing resolution and three repeats limit precision. There is no
full-data, extraction, cold-cache or universal speedup claim. Selection skips
ten trial KDEs and their Moran calculations; the two final KDEs and remaining
spatial/statistical work still run.

`bandwidth-comparison.csv` records medians/ranges, selected bandwidths, density
correlations/L1 differences, Dice overlaps and significant cell counts for all
28 configurations. `bandwidth-comparison-environment.txt` records R/spatstat
versions, candidates, seed/repeats and captured warnings. The warnings are the
existing point exclusions when significance patterns use smaller hotspot or
coldspot windows. They are retained rather than treated as bandwidth failures.

## Reproduction and verification

Run from the repository root in the validated project library:

```text
Rscript --vanilla docs/Cardinal-migration/benchmark-bandwidth.R
Rscript --vanilla docs/Cardinal-migration/benchmark-bandwidth.R --phase7
```

Without `--phase7`, only the bundled example and simulations are used. The
optional flag requires `renv/local/phase7/shiny-single.rds` from the existing
Phase 7 workflow validation; the script never reimports or edits raw spectra.
Each invocation replaces its own compact comparison reports, not the historical
Phase 7 reports. Large exports and original input remain outside Git.

Regression coverage checks that default mapping skips selectors and matches
explicit 2.25, automatic requests reproduce explicit candidate-vector maps,
Scott calls retain their behavior, custom candidates/diagnostics reach the
selector, invalid bandwidths fail before CSR generation, and Shiny records the
fixed/automatic bandwidth in portable provenance. Scientific comparisons exclude
only time-based metadata IDs assigned by point-pattern constructors.

The full source suite passes **1,269 assertions across 78 tests**, with zero
failures, errors, test warnings or skips. `bandwidth-test-results.csv` records
the per-test counts separately from the historical Phase 7 validation results.
The built source archive passes `R CMD check --no-manual` with **Status: OK**,
including the same 1,269 installed assertions, manual FWHM/image/Shiny checks,
examples and vignette rebuilding. `bandwidth-package-build.txt` and
`bandwidth-package-check.txt` retain the build/check output. A newer-build
startup notice for the development library's testthat is separate from test
warnings. Original inputs, frozen fixtures and historical Phase 7 reports are
unchanged.
