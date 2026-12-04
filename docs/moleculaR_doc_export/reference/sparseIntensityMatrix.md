# sparseIntensityMatrix: sparseIntensityMatrix Class Constructor

Source: `man/sparseIntensityMatrix.Rd` | Package: moleculaR 0.9.7

## sparseIntensityMatrix Class Constructor

### Description

An S3 class to hold mass spectrometry imaging (MSI) intensity data in a sparse representation ('Matrix::dgCMatrix' class) with additional metadata for explicit interchange with other workflows. Native extraction and probability mapping use Cardinal objects directly.

### Usage

``` R
sparseIntensityMatrix(spmat, mzAxis, coordinates)
```

### Arguments

|  |  |
|----|----|
| `spmat` | A sparse matrix of type 'Matrix::dgCMatrix' holding MSI intensity data. |
| `mzAxis` | A numeric, the overall m/z axis for the experiment. |
| `coordinates` | A two-column data.frame, the coordinates of the spectra which are stored in rows of 'spmat'. |

### Value

An S3 object 'sparseIntensityMatrix' with the following entries\

- spmat: A sparse matrix of type 'Matrix::dgCMatrix' holding MSI intensity data.

- mzAxis: A numeric, the overall m/z axis for the experiment.

- coordinates: A two-column data.frame, the coordinates of the spectra which are stored in rows of 'spmat'.
