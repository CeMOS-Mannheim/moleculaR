# filterPeaks: Filter Peaks

Source: `man/filterPeaks.Rd` | Package: moleculaR 0.9.7

## Filter Peaks

### Description

This function filters out peaks which occur in less than 'minFreq' percent of all pixels.

### Usage

``` R
filterPeaks(x, minFreq = 0.01, featureChunkSize = NULL)
```

### Arguments

|  |  |
|----|----|
| `x` | An aligned Cardinal MSImagingExperiment with known centroided status. |
| `minFreq` | Numeric between zero and one. Keep features with frequency \>= minFreq, including equality. |
| `featureChunkSize` | Native input only: optional number of feature rows per block. Default targets Cardinal's configured byte budget, or 16 MiB. |

### Details

Native frequencies count positive intensities per acquired pixel. Stored zeros are absent; duplicate shared rows remain separate features. Counts and frequencies are recomputed in featureData. Coordinates, metadata, empty feature results and completed processing history are preserved. Complete existing processing queues with Cardinal::process() first.

### Value

A filtered native Cardinal object, retaining acquired pixels.
