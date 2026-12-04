# filterDuplicates: Filter out duplicated analytes

Source: `man/filterDuplicates.Rd` | Package: moleculaR 0.9.7

## Filter out duplicated analytes

### Description

Filters out duplicated analytes based on their m/z value. Normally used for the case of CPPMs i.e. 'spp' objects carrying more than one analyte.

### Usage

``` R
filterDuplicates(spp)
```

### Arguments

|  |  |
|----|----|
| `spp` | a spatial point pattern of type 'ppp' with its 'marks' being a dataframe with two columns 'idx'and 'intensity'. |

### Value

The point pattern with one analyte metadata row per distinct mass.
