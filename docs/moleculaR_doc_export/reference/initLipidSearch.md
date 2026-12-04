# initLipidSearch: Initialize lipids search

Source: `man/initLipidSearch.Rd` | Package: moleculaR 0.9.7

## Initialize lipids search

### Description

Organize a table returned by [`loadSwissDB()`](loadSwissDB.md) into canonical lipid groups, alongside empty hit lists. Existing lipidGroup metadata are reused.

### Usage

``` R
initLipidSearch(swissdb)
```

### Arguments

|           |                                   |
|-----------|-----------------------------------|
| `swissdb` | The swiss lipids db as dataframe. |

### Value

an S3 object with three entreis; a list containing lipid entries organized into lipid classes, an additional empty 'hitslist' with the same structure and naming to store the search results and a character verctor summarizing all lipid classes in the first entry.

### See Also

[`loadSwissDB()`](loadSwissDB.md), [`batchLipidSearch()`](batchLipidSearch.md)
