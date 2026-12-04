# moleculaR: moleculaR: Spatial Probabilistic Mapping of Metabolite Ensembles in Mass Spectrometry Imaging

Source: `man/moleculaR.Rd` | Package: moleculaR 0.9.7

## moleculaR: Spatial Probabilistic Mapping of Metabolite Ensembles in Mass Spectrometry Imaging

### Description

a computational framework that introduces probabilistic mapping and point-for-point statistical testing of metabolites in tissue. It enables collective molecular projections and consequently spatially- resolved investigation of ion milieus, lipid pathways or user-defined biomolecular ensembles within the same image.

### Description

The moleculaR package provides a computational framework that introduces probabilistic mapping and point-for-point statistical testing of metabolites in tissue via Mass spectrometry imaging. It enables collective molecular projections and consequently spatially-resolved investigation of ion milieus, lipid pathways or user-defined biomolecular ensembles within the same image.

### Details

Package: moleculaR\
License: MIT\
URL: https://github.com/CeMOS-Mannheim/moleculaR/\

Use [`MPM`](MPM.md) or [`CPPM`](CPPM.md) to extract analytes and compute probability maps directly from native MSI data and a supplied FWHM model. CPPM removes repeated exact masses and standardizes analyte intensities by default; its help explains these options and how to disable them.

### Public utilities

Cardinal import, normalization, filtering, FWHM estimation, spectral plots, mass-window selection, spectral noise and spatial simulation are available independently of probability mapping. See [`readMsi`](readMsi.md), [`normalizeIntensity`](normalizeIntensity.md), [`filterPeaks`](filterPeaks.md), [`estimateFwhm`](estimateFwhm.md), [`focusPlot`](focusPlot.md), [`aggregateSpectrum`](aggregateSpectrum.md), [`shrinkData`](shrinkData.md), [`superimposeNoise`](superimposeNoise.md) and [`simulatespp`](simulatespp.md). The package walkthrough includes example workflows.
