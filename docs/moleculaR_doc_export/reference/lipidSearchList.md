# lipidSearchList: lipidSearchList Class Constructor

Source: `man/lipidSearchList.Rd` | Package: moleculaR 0.9.7

## lipidSearchList Class Constructor

### Description

Store lipid listings, detected hits and lipid class labels together. This public container can also organize results from other lipid-search workflows.

### Usage

``` R
lipidSearchList(lipidList, hitsList, allClasses)
```

### Arguments

|  |  |
|----|----|
| `lipidList` | a data.frame which lists entries of lipids. |
| `hitsList` | a data.frame holding the lipids that were detected. |
| `allClasses` | a character vector summarizing all classes taking part in the lipid search. |

### Value

An S3 object of type 'lipidSearchList'.
