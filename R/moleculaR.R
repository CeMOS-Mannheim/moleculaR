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
#' @section Public utilities:
#' Cardinal import, normalization, filtering, FWHM estimation, spectral plots,
#' mass-window selection, spectral noise and spatial simulation are available
#' independently of probability mapping. See the package walkthrough.
#' @import stats graphics grDevices utils
#' @name moleculaR
#'
"_PACKAGE"

# idx is evaluated in spatstat/data-frame masks by the public subset helpers.
utils::globalVariables("idx")
