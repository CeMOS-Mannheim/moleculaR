# .erosion: Apply erosion to an spp

Source: `man/dot-erosion.Rd` | Package: moleculaR 0.9.7

## Apply erosion to an spp

### Description

This function is equivalent to 'spatstat.geom::erosion' but applied to the 'spp' object and retains its attributes

### Usage

``` R
.erosion(spp)
```

### Arguments

|       |                                                  |
|-------|--------------------------------------------------|
| `spp` | A spatial point pattern (object of class `spp`). |

### Value

Another 'spp' object with its window eroded on the edges with a fixed r = 0.5 length units (pixels).
