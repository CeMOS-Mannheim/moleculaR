# SwissLipids download snapshots

`swisslipids-speciesOnly-dec2026.tsv` is the current default for `loadSwissDB()`.
It is the complete prepared result of running the loader on the user-provided
December 2026 `data-external/lipids.tsv`. The raw download remains outside the
package. December 2026 labels the supplied download, not an independently
verified official release date; checksums identify the exact source and output.

The 687,497,215-byte raw file has 779,257 nonempty rows: 10,347 Species rows,
of which 28 have an empty abbreviation. The bundled table contains 10,319 rows,
all 29 source columns (including MetaNetX), and three derived grouping columns.
Two trailing spaces in adduct headers are normalized. One invalid UTF-8 record
at the isomeric level is excluded before decoding; no Species record is lost.
The loader streams raw line chunks rather than constructing the full raw table.

The same Species IDs/order and all four search-adduct masses are present in the
2020 and 2026 sources. The new source updates PMID values in 99 retained rows
and adds MetaNetX metadata. The current parser also corrects the canonical class
of 380 `BMP(...) | LBPA(...)` aliases to `BMP(x:x)`, preserving all alias text,
chain-prefix distinctions, carbon counts and double-bond counts. This corrects
grouping metadata without changing theoretical masses or extraction rules.

`swisslipids-dec2026-provenance.csv` contains source/output hashes and import
counts. `swisslipids-dec2026-level-counts.csv` records the raw hierarchy counts.
The development generator is `docs/Cardinal-migration/prepare-swisslipids-2026.R`;
its column comparison is `docs/Cardinal-migration/swisslipids-2026-comparison.csv`.

`swisslipids-speciesOnly-sep2020.tsv` and the lipid RDSs in `shiny-example/` remain
unchanged for backup/reference. Their historical cached grouping metadata may
differ from current alias handling. For a live historical-source comparison,
pass the 2020 TSV path to `loadSwissDB(path)`; it uses the current parser.

Current example helpers, example export and both Shiny sources use the new
default through `loadSwissDB()`. Existing spectra, annotations, calibration and
crop provenance are unchanged. The walkthrough explicitly creates `sldb` and
demonstrates class, adduct and saturation CPPMs using the current table.
