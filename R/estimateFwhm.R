#' Estimation of fwhm as a function of m/z axis
#'
#' Estimate FWHM as a function of m/z from spectra, or use an approximate
#' instrument model when spectra are unavailable.
#'
#' @param s A numeric profile returned by [readSingleSpect()], a list/data frame
#'   with mz/intensity vectors, a list of those profiles, a native Cardinal
#'   object with known profile status, or an mz/fwhm table of precomputed widths
#'   (optional snr column). A numeric m/z vector can be paired with intensity.
#'   supply NULL to use [useDefaultFwhm()].
#' @param spectraSampling  an integer specifying how many spectra should be used for fwhm estimation
#' (the lower the faster) for a list or Cardinal experiment. Defaults to 10.
#' @param peakSampling  an integer specifying how many detected peaks (in each spectrum) to consider for fwhm estimation,
#' the lower the faster. Defaults to 1000.
#' @param numCores Positive worker count for native Cardinal processing. The
#'   default is serial; values above one use Snow workers.
#' @param smoothingMethod a character, one of `c('loess','superSmoother')`, the method that is used for fitting a smoothing curve to
#' represent fwhm as a function of m/z. Defaults to `loess` which produced better fits but takes
#' longer to compute.
#' @param SNR an optional numeric, the minimum SNR level of the peaks that are used for fwhm estimation.
#' @param plot      whether to plot the result.
#' @param savePlot  either \code{NULL} or file path to save a plot as svg.
#' @param modality Instrument type used only when `s` is `NULL`: `"FTICR"`
#' (default), `"TOF-reflector"`, or `"TIMS-TOF"`. Aliases `"TOF"` and
#' `"timsTOF"` are accepted.
#' @param userMassRes Optional resolving power and reference m/z, supplied as
#' `c(massRes = 150000, mass = 400)`. Used only when `s` is `NULL`.
#' @param constant Logical; use a constant width instead of the instrument
#' model when `s` is `NULL`. Passed to [useDefaultFwhm()].
#' @param mz Optional numeric mass vector paired with intensity, instead of s.
#' @param intensity Numeric profile intensities paired with numeric s or mz.
#' @param peakIndices Optional unique sample indices for one numeric profile.
#'   Supplying these isolates peak-width calculations from automatic picking.
#' @param peakMethod Native Cardinal peakPick method; default diff. Other
#'   supported methods are sd, mad, quantile, filter and cwt.
#' @param BPPARAM Optional native BiocParallel backend; keep numCores at one when
#'   supplying it. Caller-started backends retain their lifecycle.
#'
#' @details
#' When `s` is omitted or `NULL`, [useDefaultFwhm()] supplies an approximate
#' model and a message reports the instrument and resolving power assumed.
#' Defaults are 123000 (FTICR), 10000 (TOF-reflector), and 40000 (TIMS-TOF),
#' all at m/z 249. FTICR scales the bundled nonlinear curve; TOF models use
#' constant resolving power. Measured widths are preferable when available.
#' Invalid spectra or failed estimation raise errors rather than using a default.
#' Sampling, smoothing and SNR settings apply only to supplied spectra.
#'
#' Native automatic picking uses Cardinal, which can select different peaks
#' from the historical MALDIquant SuperSmoother detector. The half-height linear
#' interpolation and the loess/SuperSmoother curve-fitting choices are preserved.
#' Sampling uses R's random stream; set.seed() makes selected spectra and peaks
#' reproducible. Only selected Cardinal profiles are retrieved. Profile masses
#' must be strictly increasing; select one run and complete queued processing
#' explicitly before fitting a Cardinal experiment.
#' Known centroided or unknown-status Cardinal input cannot supply measured
#' widths directly. Use a native mz/fwhm table when widths were measured elsewhere.
#' Invalid/unbounded calculated widths are discarded with a warning and recorded;
#' at least five distinct valid width samples are required for native fitting.
#'
#' @return
#' An S3 `fwhm` object containing `fwhmInterpolator`, `peaks`, and `fwhmVals`.
#' For default models, widths are model predictions rather than measurements.
#' Native measured models also contain estimation metadata recording sampled
#' spectra, peak selection, detected/discarded counts and processing settings.
#'
#' @examples
#' fticr <- estimateFwhm()
#' timstof <- estimateFwhm(modality = "TIMS-TOF")
#' custom <- estimateFwhm(userMassRes = c(massRes = 150000, mass = 400))
#' getFwhm(custom, 400)
#' # With measured data: estimateFwhm(s = spectra)
#'
#' @export
#' @md
#'
estimateFwhm            <- function(s = NULL, spectraSampling = 10, peakSampling = 1000,
                                    numCores = 1, smoothingMethod = "loess",
                                    SNR = 5, plot = FALSE, savePlot = NULL,
                                    modality = "FTICR", userMassRes = NULL,
                                    constant = FALSE, mz = NULL, intensity = NULL,
                                    peakIndices = NULL, peakMethod = "diff", BPPARAM = NULL) {

    if (!is.null(s) || !is.null(mz) || !is.null(intensity)) {
        return(.estimateNativeFwhm(s, spectraSampling, peakSampling, numCores,
            smoothingMethod, SNR, plot, savePlot, mz, intensity, peakIndices,
            peakMethod, BPPARAM))
    }
    if (!is.null(peakIndices) || !is.null(BPPARAM)) {
        stop("peakIndices and BPPARAM require native measured spectra.")
    }
      if(is.null(s)){
            model <- useDefaultFwhm(userMassRes = userMassRes,
                                    modality = modality, constant = constant)
            instrument <- switch(modality, "TOF" = "TOF-reflector",
                                  "timsTOF" = "TIMS-TOF", modality)
            instrument <- match.arg(instrument, c("FTICR", "TOF-reflector", "TIMS-TOF"))
            referenceMass <- if(is.null(userMassRes)) 249 else {
                  if(is.null(names(userMassRes))) userMassRes[2] else userMassRes[["mass"]]
            }
            resolution <- referenceMass / getFwhm(model, referenceMass)
            message("No spectra supplied; using approximate ", instrument,
                    if(constant) " constant-width" else "",
                    " FWHM model (resolving power ", signif(resolution, 7),
                    " at m/z ", referenceMass, "). Measured widths are preferable when available.")
            .plotFwhmResult(model, plot, savePlot)
            return(model)
      }

}

.plotFwhmResult <- function(model, plot, savePlot){
      if(plot) graphics::plot(model)
      if(!is.null(savePlot)){
            grDevices::svg(filename = savePlot, width = 12, height = 8)
            on.exit(grDevices::dev.off(), add = TRUE)
            graphics::plot(model)
      }
      invisible(NULL)
}

# Existing smoothing definitions are independent of spectral representation.
.superSmoother <- function(x, y){

      #// use super smoother to get a smooth curve
      sm           <- supsmu(x = x, y = y, bass = 10)

      #// create the linear interpolation function
      return(approxfun(x = sm$x, y = sm$y, rule = 2))
}

#// compute the fwhm interpolating function by loess method
.loess <- function(data){

      #// use loess to get a smooth curve
      lo           <- loess(fwhmValues ~ peaks, data,
                            control=loess.control(surface="direct"))

      #// create the linear interpolation function
      return(function(x) {predict(object = lo, newdata = x)})
}
