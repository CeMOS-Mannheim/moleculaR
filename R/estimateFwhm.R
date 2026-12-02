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
estimateFwhm <- function(s = NULL, spectraSampling = 10, peakSampling = 1000,
                         numCores = 1, smoothingMethod = "loess",
                         SNR = 5, plot = FALSE, savePlot = NULL,
                         modality = "FTICR", userMassRes = NULL,
                         constant = FALSE, mz = NULL, intensity = NULL,
                         peakIndices = NULL, peakMethod = "diff", BPPARAM = NULL) {
    # With no measured input, return the requested instrument approximation.
    if (is.null(s) && is.null(mz) && is.null(intensity)) {
        if (!is.null(peakIndices) || !is.null(BPPARAM)) {
            stop("peakIndices and BPPARAM require native measured spectra.")
        }
        model <- useDefaultFwhm(
            userMassRes = userMassRes,
            modality = modality, constant = constant
        )
        instrument <- switch(modality,
            "TOF" = "TOF-reflector",
            "timsTOF" = "TIMS-TOF",
            modality
        )
        instrument <- match.arg(instrument, c("FTICR", "TOF-reflector", "TIMS-TOF"))
        referenceMass <- if (is.null(userMassRes)) {
            249
        } else {
            if (is.null(names(userMassRes))) {
                userMassRes[2]
            } else {
                userMassRes[["mass"]]
            }
        }
        resolution <- referenceMass / getFwhm(model, referenceMass)
        message(
            "No spectra supplied; using approximate ", instrument,
            if (constant) {
                " constant-width"
            } else {
                ""
            },
            " FWHM model (resolving power ", signif(resolution, 7),
            " at m/z ", referenceMass, "). Measured widths are preferable when available."
        )
        .plotFwhmResult(model, plot, savePlot)
        return(model)
    }

    # Measured data follow the same sampling, half-height and fitting steps.
    for (name in c("spectraSampling", "peakSampling")) {
        value <- get(name)
        if (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
            value < 1 || value != floor(value)) {
            stop(name, " must be a positive integer.")
        }
    }
    if (!is.numeric(SNR) || length(SNR) != 1L || !is.finite(SNR) || SNR < 0) {
        stop("SNR must be finite and non-negative.")
    }
    smoothingMethod <- match.arg(smoothingMethod, c("loess", "superSmoother"))
    peakMethod <- match.arg(peakMethod, c("diff", "sd", "mad", "quantile", "filter", "cwt"))
    if (!is.logical(plot) || length(plot) != 1L || is.na(plot)) {
        stop("plot must be TRUE or FALSE.")
    }
    backend <- .msiBatchBackend(numCores, BPPARAM)

    if (!is.null(mz)) {
        if (!is.null(s)) {
            stop("Supply either s or mz/intensity, not both.")
        }
        s <- .numericSpectrum(mz, intensity)
    } else if (is.numeric(s)) {
        s <- .numericSpectrum(s, intensity)
    } else if (!is.null(intensity)) {
        stop("intensity requires a numeric s or mz vector.")
    }

    imaging <- .msiIsObject(s)
    if (imaging) {
        .msiCheckProcessing(s)
        if (length(unique(.msiRun(s))) != 1L) {
            stop("Select one run before fitting a measured FWHM model.")
        }
        if (!identical(ProtGenerics::centroided(s), FALSE)) {
            stop("Measured FWHM requires known profile spectra; centroided/unknown data need separately supplied precomputed widths.")
        }
        n <- .msiNumberOfPixels(s)
        read <- function(i) {
            .msiSpectrumVectors(s, i)
        }
    } else {
        inputs <- if (.msiIsNumericSpectrum(s)) {
            list(s)
        } else {
            s
        }
        if (!is.list(inputs) || !length(inputs) ||
            !all(vapply(inputs, .msiIsNumericSpectrum, logical(1)))) {
            stop("s must contain native mz/intensity profiles or mz/fwhm tables.")
        }
        n <- length(inputs)
        read <- function(i) {
            inputs[[i]]
        }
    }
    if (!is.null(peakIndices) && n != 1L) {
        stop("peakIndices applies to one profile; use precomputed mz/fwhm tables for multiple spectra.")
    }
    selected <- if (n == 1L) {
        1L
    } else {
        sample(seq_len(n), min(n, spectraSampling))
    }
    widths <- vector("list", length(selected))
    discarded <- integer(length(selected))
    detected <- integer(length(selected))
    choices <- character(length(selected))
    started <- !BiocParallel::bpisup(backend)
    if (started) {
        .msiStartBackend(backend)
        on.exit(BiocParallel::bpstop(backend), add = TRUE)
    }
    notified <- FALSE
    for (k in seq_along(selected)) {
        input <- read(selected[k])
        if ("fwhm" %in% names(input)) {
            .msiValidateMasses(input$mz)
            if (!is.numeric(input$fwhm) || !length(input$fwhm) || length(input$fwhm) != length(input$mz) ||
                any(!is.finite(input$fwhm)) || any(input$fwhm <= 0)) {
                stop("Precomputed fwhm values must be positive finite numbers matching mz.")
            }
            keep <- rep(TRUE, length(input$mz))
            if (!is.null(input$snr)) {
                if (!is.numeric(input$snr) || length(input$snr) != length(input$mz) ||
                    any(!is.finite(input$snr)) || any(input$snr < 0)) {
                    stop("Precomputed snr must be finite non-negative values matching mz.")
                }
                keep <- input$snr >= SNR
            }
            table <- data.frame(peaks = input$mz[keep], fwhmValues = input$fwhm[keep])
            choices[k] <- "precomputed"
        } else {
            profile <- .numericSpectrum(input$mz, input$intensity)
            if (is.null(peakIndices)) {
                if (!notified) {
                    message("Using Cardinal ", peakMethod, " peak detection for measured FWHM (SNR ", SNR, ").")
                    notified <- TRUE
                }
                indices <- .msiPickProfile(profile, peakMethod, SNR, backend)
                choices[k] <- paste0("Cardinal::peakPick/", peakMethod)
            } else {
                indices <- peakIndices
                choices[k] <- "supplied peakIndices"
            }
            table <- data.frame(
                peaks = profile$mz[indices],
                fwhmValues = .estimatePeakWidths(profile$mz, profile$intensity, indices)
            )
        }
        detected[k] <- nrow(table)
        valid <- is.finite(table$fwhmValues) & table$fwhmValues > 0
        discarded[k] <- sum(!valid)
        table <- table[valid, , drop = FALSE]
        if (nrow(table) > peakSampling) {
            table <- table[sample(seq_len(nrow(table)), peakSampling), , drop = FALSE]
        }
        widths[[k]] <- table[order(table$peaks), , drop = FALSE]
    }
    table <- do.call(rbind, widths)
    table <- table[order(table$peaks), , drop = FALSE]
    if (sum(discarded)) {
        warning("Discarded ", sum(discarded), " unbounded or invalid measured peak widths.")
    }
    if (length(unique(table$peaks)) < 5L) {
        stop("At least five distinct valid peak widths are required for FWHM fitting.")
    }
    interpolator <- switch(smoothingMethod,
        loess = .loess(table),
        superSmoother = .superSmoother(table$peaks, table$fwhmValues)
    )
    result <- fwhm(interpolator, table$peaks, table$fwhmValues)
    result$estimation <- list(
        selectedSpectra = selected, detectedPeaks = detected,
        discardedWidths = discarded, peakSelection = choices, SNR = SNR,
        peakSampling = peakSampling, smoothingMethod = smoothingMethod,
        Cardinal = as.character(utils::packageVersion("Cardinal"))
    )
    .plotFwhmResult(result, plot, savePlot)
    result
}

# Plot on the current device or a separate SVG device, closing only the latter.
.plotFwhmResult <- function(model, plot, savePlot) {
    if (plot) {
        graphics::plot(model)
    }
    if (!is.null(savePlot)) {
        grDevices::svg(filename = savePlot, width = 12, height = 8)
        on.exit(grDevices::dev.off(), add = TRUE)
        graphics::plot(model)
    }
    invisible(NULL)
}

# Existing smoothing definitions are independent of spectral representation.
.superSmoother <- function(x, y) {
    # use super smoother to get a smooth curve
    sm <- supsmu(x = x, y = y, bass = 10)

    # create the linear interpolation function
    return(approxfun(x = sm$x, y = sm$y, rule = 2))
}

# compute the fwhm interpolating function by loess method
.loess <- function(data) {
    # use loess to get a smooth curve
    lo <- loess(fwhmValues ~ peaks, data,
        control = loess.control(surface = "direct")
    )

    # create the linear interpolation function
    return(function(x) {
        predict(object = lo, newdata = x)
    })
}

# Native measured FWHM adapters. Peak selection belongs to Cardinal; the
# half-height interpolation and curve fitting retain moleculaR's definitions.

# Recognize a profile or precomputed-width table without reading a Cardinal object.
.msiIsNumericSpectrum <- function(x) {
    is.list(x) && "mz" %in% names(x) && any(c("intensity", "fwhm") %in% names(x))
}

# Walk outwards from each peak to its half-height crossings, then interpolate
# between adjacent samples. Peaks without two bounded crossings return NA.
.estimatePeakWidths <- function(mz, intensity, peakIndices) {
    profile <- .numericSpectrum(mz, intensity)
    n <- length(profile$mz)
    if (!is.numeric(peakIndices) || any(!is.finite(peakIndices)) ||
        any(peakIndices != floor(peakIndices)) || any(peakIndices < 1 | peakIndices > n) ||
        anyDuplicated(peakIndices)) {
        stop("peakIndices must contain unique valid sample indices.")
    }
    vapply(peakIndices, function(i) {
        if (i <= 1 || i >= n || intensity[i] <= 0) {
            return(NA_real_)
        }
        half <- intensity[i] / 2
        left <- right <- i
        while (left > 1 && intensity[left] > half) {
            left <- left - 1L
        }
        while (right < n && intensity[right] > half) {
            right <- right + 1L
        }
        if (intensity[left] > half || intensity[right] > half) {
            return(NA_real_)
        }
        xleft <- stats::approx(intensity[left:(left + 1)], mz[left:(left + 1)], xout = half)$y
        xright <- stats::approx(intensity[(right - 1):right], mz[(right - 1):right], xout = half)$y
        abs(xleft - xright)
    }, numeric(1))
}

.msiPickProfile <- function(profile, peakMethod, SNR, backend) {
    # Only this selected profile is materialized. Never peak-pick the complete
    # MSI experiment merely to estimate a calibration from a few spectra.
    input <- Cardinal::MSImagingArrays(
        spectraData = list(mz = list(profile$mz), intensity = list(profile$intensity)),
        pixelData = Cardinal::PositionDataFrame(data.frame(x = 1, y = 1)),
        centroided = FALSE, continuous = FALSE
    )
    picked <- Cardinal::process(Cardinal::peakPick(input, method = peakMethod, SNR = SNR),
        BPPARAM = backend, verbose = FALSE
    )
    peaks <- as.numeric(Cardinal::mz(picked)[[1]])
    if (!length(peaks)) {
        return(integer())
    }
    left <- pmax(1L, pmin(length(profile$mz), findInterval(peaks, profile$mz)))
    right <- pmin(length(profile$mz), left + 1L)
    indices <- ifelse(abs(profile$mz[right] - peaks) < abs(profile$mz[left] - peaks), right, left)
    sort(unique(indices))
}
