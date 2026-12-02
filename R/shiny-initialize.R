# Parse comma, semicolon or whitespace separated positive masses and grid spacings.
.shinyNumbers <- function(text, label = "m/z values") {
    if (!is.character(text) || length(text) != 1L || is.na(text) || !nzchar(trimws(text))) {
        stop("Enter ", label, ".")
    }
    if (grepl("(^[,;]|[,;][[:space:]]*[,;]|[,;][[:space:]]*$)", trimws(text))) {
        stop("Missing entry in ", label, ".")
    }
    tokens <- strsplit(trimws(text), "[,;[:space:]]+")[[1]]
    numbers <- suppressWarnings(as.numeric(tokens))
    if (!length(numbers) || any(!is.finite(numbers)) || any(numbers <= 0)) {
        stop(label, " must be positive finite numbers.")
    }
    numbers
}

# Return one spectrum's mass limits; empty spectra do not affect combined bounds.
.shinyMzRange <- function(mz) {
    .msiValidateMasses(mz)
    if (length(mz)) {
        range(mz)
    } else {
        c(Inf, -Inf)
    }
}

# Combine mass bounds without loading the complete intensity payload.
.shinyMassLimits <- function(x) {
    if (methods::is(x, "MSImagingExperiment")) {
        limits <- .shinyMzRange(Cardinal::mz(x))
    } else {
        # Read only the m/z arrays; never unlist all masses or read intensities.
        bounds <- Cardinal::spectrapply(x, .shinyMzRange,
            spectra = "mz", simplify = TRUE,
            verbose = FALSE, BPPARAM = BiocParallel::SerialParam()
        )
        bounds <- matrix(as.numeric(bounds), nrow = 2)
        limits <- c(min(bounds[1, ]), max(bounds[2, ]))
    }
    if (any(!is.finite(limits))) {
        stop("The selected data contain no valid measured masses.")
    }
    limits
}

# Snapshot data/model settings for stale-result detection and export provenance.
.shinyDataSettings <- function(input, runs = character()) {
    source <- .shinyValue(input$fwhmSource, "default")
    run <- .shinyValue(input$run, "")
    if (length(runs) == 1L) {
        run <- runs[1]
    }
    roi <- if (isTRUE(input$useRoi)) {
        c(input$xMin, input$xMax, input$yMin, input$yMax)
    } else {
        NULL
    }
    spacing <- trimws(.shinyValue(input$pixelSpacing, ""))
    list(
        run = run, roi = roi, useRoi = isTRUE(input$useRoi), pixelSpacing = spacing,
        checkBinary = isTRUE(input$checkBinary), normalization = .shinyValue(input$normalization, "none"),
        scale = if (identical(input$normalizationScale, "unit")) {
            1
        } else {
            NA_real_
        },
        standardMz = if (identical(input$normalization, "IS")) {
            input$standardMz
        } else {
            NULL
        },
        standardTol = if (identical(input$normalization, "IS")) {
            input$standardTol
        } else {
            NULL
        },
        fwhmSource = source,
        modality = if (source == "default") {
            .shinyValue(input$fwhmModality, "FTICR")
        } else {
            NULL
        },
        resolution = if (source == "default" && isTRUE(input$customMassRes)) {
            c(massRes = input$fwhmMassRes, mass = input$fwhmMass)
        } else {
            NULL
        },
        header = if (source == "spectrum") {
            isTRUE(input$profileHeader)
        } else {
            NULL
        },
        peakMethod = if (source == "spectrum") {
            .shinyValue(input$peakMethod, "diff")
        } else {
            NULL
        },
        SNR = if (source == "spectrum") {
            .shinyValue(input$profileSnr, 5)
        } else {
            NULL
        },
        profile = if (source == "spectrum") {
            .shinyUploadStamp(input$spectrFile)
        } else {
            NULL
        },
        annotations = .shinyUploadStamp(input$annotationFile)
    )
}

# Prepare the selected approximate or measured FWHM model and its user-facing label.
.shinyModel <- function(settings, profilePath) {
    if (identical(settings$fwhmSource, "default")) {
        if (!is.null(settings$resolution) && length(settings$resolution) != 2L) {
            stop("Supply resolving power and reference m/z.")
        }
        model <- suppressMessages(estimateFwhm(modality = settings$modality, userMassRes = settings$resolution))
        reference <- if (is.null(settings$resolution)) {
            249
        } else {
            unname(settings$resolution["mass"])
        }
        description <- paste0(
            "Approximate ", settings$modality, "; resolving power ",
            signif(reference / getFwhm(model, reference), 7), " at m/z ", reference, "."
        )
    } else if (identical(settings$fwhmSource, "spectrum")) {
        if (is.null(profilePath)) {
            stop("Upload a separate profile spectrum TSV to estimate measured widths.")
        }
        model <- suppressMessages(estimateFwhm(readSingleSpect(profilePath, header = settings$header),
            peakMethod = settings$peakMethod, SNR = settings$SNR, peakSampling = .Machine$integer.max
        ))
        description <- paste0("FWHM estimated from the separate uploaded profile spectrum; Cardinal ", settings$peakMethod, ".")
    } else {
        stop("Choose an instrument model or a separate profile spectrum.")
    }
    list(model = model, description = description)
}

# Invalidate prior results, prepare the chosen native dataset, then publish the
# new state only after its run, ROI, model and normalization have succeeded.
.shinyInitialize <- function(state, input, source, examplePath, progress = function(...) {
                                 NULL
                             }) {
    state$ready <- FALSE
    state$result <- NULL
    state$cache <- .shinyCache()
    state$msData <- NULL
    .shinyRemove(state$normalizedPath, state$root)
    state$normalizedPath <- NULL
    progress(0.1, "Preparing files")
    if (source == "upload") {
        stamp <- .shinyUploadStamp(input$imzmlFile)
        if (is.null(state$sourcePath) || !identical(stamp, state$uploadStamp)) {
            pair <- .shinyCopyPair(input$imzmlFile, state$root)
            .shinyRemove(state$datasetDirectory, state$root)
            state$sourcePath <- pair$path
            state$datasetDirectory <- pair$directory
            state$sourceName <- pair$filename
            state$uploadStamp <- stamp
        }
    } else {
        state$sourcePath <- file.path(examplePath, "example.imzML")
        state$sourceName <- "Reduced glioblastoma example (32 x 32 coordinate crop)"
        if (is.null(input$lipidFile)) {
            state$lipids <- loadSwissDB()[, .shinyLipidColumns(), drop = FALSE]
        }
    }
    settings <- .shinyDataSettings(input)
    progress(0.2, "Reading centroided MSI")
    candidate <- readMsi(state$sourcePath,
        memory = FALSE, as = "MSImagingArrays",
        check = settings$checkBinary, verbose = FALSE
    )
    state$runs <- unique(.msiRun(candidate))
    if (length(state$runs) == 1L) {
        settings$run <- state$runs[1]
    }
    if (!nzchar(settings$run) || !settings$run %in% state$runs) {
        stop("Select one experimental run, then initialize again.")
    }
    candidate <- .msiSelectPixels(candidate, which(.msiRun(candidate) == settings$run))
    if (!isTRUE(ProtGenerics::centroided(candidate))) {
        stop("MSI must be tagged centroided. Peak-pick profile MSI explicitly in Cardinal before upload; a separate profile TSV only estimates widths.")
    }
    coordinates <- .msiCoordinates(candidate)
    state$coordinateBounds <- lapply(coordinates, range)
    if (settings$useRoi) {
        bounds <- settings$roi
        if (!is.numeric(bounds) || length(bounds) != 4L || any(!is.finite(bounds)) || bounds[1] > bounds[2] || bounds[3] > bounds[4]) {
            stop("Enter valid x/y ROI bounds.")
        }
        pixels <- which(coordinates$x >= bounds[1] & coordinates$x <= bounds[2] & coordinates$y >= bounds[3] & coordinates$y <= bounds[4])
        if (!length(pixels)) {
            stop("The ROI contains no acquired pixels.")
        }
        candidate <- .msiSelectPixels(candidate, pixels)
    }
    .msiValidate(candidate, extraction = TRUE)
    spacing <- if (nzchar(settings$pixelSpacing)) {
        .shinyNumbers(settings$pixelSpacing, "pixel spacing")
    } else {
        NULL
    }
    if (!is.null(spacing) && !length(spacing) %in% c(1L, 2L)) {
        stop("Pixel spacing needs one or two values.")
    }
    progress(0.35, "Preparing tissue window and FWHM model")
    window <- tryCatch(createSpatialWindow(.msiCoordinates(candidate), pixelSize = spacing, plot = FALSE),
        error = function(e) {
            stop("Cannot infer the tissue grid. Supply pixel spacing or choose a larger ROI. ", conditionMessage(e))
        }
    )
    profile <- if (settings$fwhmSource == "spectrum") {
        .shinyAuxiliary(state, input$spectrFile, "profile", "tsv")
    } else {
        NULL
    }
    model <- .shinyModel(settings, profile)
    annotationPath <- .shinyAuxiliary(state, input$annotationFile, "annotations", "csv")
    annotations <- if (!is.null(annotationPath)) {
        .readVerifiedMasses(annotationPath)
    } else if (source == "example") {
        .readVerifiedMasses(file.path(examplePath, "annotations.csv"))
    } else {
        NA_real_
    }
    progress(0.5, "Inspecting measured mass range")
    limits <- .shinyMassLimits(candidate)
    if (settings$normalization != "none") {
        progress(0.65, "Normalizing intensities")
        path <- tempfile("normalized-", tmpdir = state$root, fileext = ".bin")
        # Track the owned target before writing so a failed/partial write is
        # retired on the next initialization as well as on session closure.
        state$normalizedPath <- path
        candidate <- normalizeIntensity(candidate, settings$normalization,
            scale = settings$scale,
            mz = settings$standardMz, tol = settings$standardTol, outfile = path
        )
    }
    state$msData <- candidate
    state$fwhmObj <- model$model
    state$modelDescription <- model$description
    state$spwin <- window
    state$massLimits <- limits
    state$verifiedMasses <- annotations
    state$appliedSettings <- settings
    state$ready <- TRUE
    state$message <- paste0(
        "Ready: ", .msiNumberOfPixels(candidate), " acquired pixels; m/z ",
        paste(signif(limits, 7), collapse = " to "), ". ", model$description
    )
    progress(1, "Ready")
    invisible(TRUE)
}
