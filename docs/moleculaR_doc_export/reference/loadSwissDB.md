# loadSwissDB: Load the bundled or a downloaded SwissLipids species database

Source: `man/loadSwissDB.Rd` | Package: moleculaR 0.9.7

## Load the bundled or a downloaded SwissLipids species database

### Description

Load the filtered December 2026 download bundled with moleculaR, or prepare another SwissLipids TSV. Supply the returned table as `sldb` to [`batchLipidSearch()`](batchLipidSearch.md) for lipid searches and collective projection probability maps (CPPMs).

### Usage

``` R
loadSwissDB(path = NULL)
```

### Arguments

|  |  |
|----|----|
| `path` | Optional path to a raw or previously filtered SwissLipids TSV (also accepts gzip-compressed TSVs). NULL loads the bundled `swisslipids-speciesOnly-dec2026.tsv`. No download is performed. |

### Details

#### Why filter to Species?

SwissLipids describes lipids at several structural resolutions. **Species** represents summed chain composition: `PC(34:1)` describes a phosphatidylcholine with 34 carbons and one double bond across its fatty-acyl chains. Molecular subspecies identify individual chains, for example `⁠PC(16:0_18:1)⁠`; structural subspecies add chain positions, such as `PC(16:0/18:1)`; isomeric subspecies add details such as double-bond positions and geometry.

moleculaR's lipid search uses precursor m/z values and FWHM-based intervals. These alone do not establish the individual chains, positions or stereochemistry. Keeping Species rows reduces redundant structural candidates at the same precursor mass. The filter selects existing Species records; it does not merge descendants, deduplicate masses or establish a unique lipid identification. Isobaric species and ambiguity between classes can remain.

#### Why require an abbreviation?

The current metadata parser uses `⁠Abbreviation*⁠` to derive `numDoubleBond`, `lipidGroup` and `chainLength`. For `PC(34:1)` these are 1, `PC(x:x)` and 34. Missing, empty or whitespace-only abbreviations are excluded. This is a parser requirement; excluded entries may still be chemically valid and mass-searchable with different metadata handling.

Multiple aliases, such as `BMP(34:1) | LBPA(34:1)`, are retained in the original column. The first alias supplies the canonical group (`BMP(x:x)`); all aliases must agree on chain composition. Unsupported or inconsistent shorthand raises an error with the affected Lipid IDs instead of silently assigning metadata.

#### Import and bundled snapshots

Raw files are scanned in bounded line chunks and only eligible Species rows are parsed into a table. Retained rows must be UTF-8. Invalid text in discarded records cannot truncate the import. Header whitespace is trimmed, including trailing spaces in adduct-column names. All source columns and their row order are retained. The three derived columns are recomputed, so saving and reloading a prepared table does not duplicate them. Empty numeric fields remain NA.

December 2026 refers to the user-provided download date, not an independently verified provider release date. Source checksums and filter counts are packaged beside the table. The September 2020 TSV remains available as `swisslipids-speciesOnly-sep2020.tsv` for reference. Its original cached example metadata are preserved separately; current defaults use this loader.

### Value

A data frame of Species rows with an abbreviation, all source columns, and `numDoubleBond`, `lipidGroup`, `chainLength`. The `swisslipids` attribute records the source basename, rows scanned, Species rows, blank abbreviations excluded, rows retained and invalid UTF-8 records discarded before parsing.

### References

Aimo et al. (2015). The SwissLipids knowledgebase for lipid biology. *Bioinformatics* 31:2860-2866. <https://doi.org/10.1093/bioinformatics/btv285>.

### See Also

[`batchLipidSearch()`](batchLipidSearch.md), [`subsetAnalytes()`](subsetAnalytes.md), [`transformIntensity()`](transformIntensity.md), [`probMap()`](probMap.md), [`readExampleData()`](readExampleData.md)

### Examples

``` R
sldb <- loadSwissDB()
nrow(sldb)
head(sldb[, c("Lipid ID", "Abbreviation*", "lipidGroup")])
attr(sldb, "swisslipids")
# A separately downloaded raw TSV:
# sldb <- loadSwissDB("data-external/lipids.tsv")
# Preserved historical source; grouping uses the current parser:
oldPath <- system.file("extdata", "swisslipids-speciesOnly-sep2020.tsv",
    package = "moleculaR", mustWork = TRUE
)
oldSldb <- loadSwissDB(oldPath)
```
