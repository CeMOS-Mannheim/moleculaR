#' moleculaR: Spatial Probabilistic Mapping of Metabolite Ensembles in Mass Spectrometry Imaging
#'
#' @section Description:
#'
#' The moleculaR package provides a computational framework that introduces probabilistic mapping
#' and point-for-point statistical testing of metabolites in tissue via Mass spectrometry imaging.
#' It enables collective molecular projections and consequently spatially-resolved investigation
#' of ion milieus, lipid pathways or user-defined biomolecular ensembles within the same image.
#'
#' @section Details:
#'
#' Package:  moleculaR \cr
#' License:  MIT \cr
#' URL:  https://github.com/CeMOS-Mannheim/moleculaR/  \cr
#'
#' Use \code{\link{MPM}} or \code{\link{CPPM}} to extract analytes and compute
#' probability maps directly from native MSI data and a supplied FWHM model.
#' CPPM removes repeated exact masses and standardizes analyte intensities by
#' default; its help explains these options and how to disable them.
#'
#' @section Public utilities:
#' Cardinal import, normalization, filtering, FWHM estimation, spectral plots,
#' mass-window selection, spectral noise and spatial simulation are available
#' independently of probability mapping. See \code{\link{readMsi}},
#' \code{\link{normalizeIntensity}}, \code{\link{filterPeaks}},
#' \code{\link{estimateFwhm}}, \code{\link{focusPlot}},
#' \code{\link{aggregateSpectrum}},
#' \code{\link{shrinkData}}, \code{\link{superimposeNoise}} and
#' \code{\link{simulatespp}}. The package walkthrough includes example workflows.
#' @import stats graphics grDevices utils
#' @name moleculaR
#'
"_PACKAGE"

# idx is evaluated in spatstat/data-frame masks by the public subset helpers.
utils::globalVariables("idx")
