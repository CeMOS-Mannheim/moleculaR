# List the species metadata needed by lipid selection and native batch queries.
.shinyLipidColumns <- function() {
    c(
        "Lipid ID", "Formula (pH7.3)", "Abbreviation*", "numDoubleBond", "lipidGroup", "chainLength",
        "Exact m/z of [M-H]-", "Exact m/z of [M+H]+", "Exact m/z of [M+Na]+", "Exact m/z of [M+K]+"
    )
}

# Select species and adducts for the chosen class, ion or saturation grouping.
.shinyLipidSelection <- function(database, mode, lipidClass, ion, saturation, adducts) {
    if (!all(.shinyLipidColumns() %in% names(database))) {
        stop("The lipid database lacks required species metadata.")
    }
    if (mode == "class") {
        selected <- database$lipidGroup == lipidClass
    } else {
        groups <- c(
            "LPA(x:x)", "LPC(x:x)", "LPE(x:x)", "LPG(x:x)", "LPI(x:x)", "LPS(x:x)",
            "PA(x:x)", "PC(x:x)", "PE(x:x)", "PG(x:x)", "PI(x:x)", "PS(x:x)"
        )
        selected <- database$lipidGroup %in% groups
        if (mode == "ion") {
            adducts <- ion
        } else if (mode == "saturation") {
            count <- database$numDoubleBond
            selected <- selected & switch(saturation,
                sat = count == 0,
                mono = count == 1,
                di = count == 2,
                poly = count > 2,
                stop("Choose a saturation group.")
            )
        } else {
            stop("Choose a lipid grouping.")
        }
    }
    labels <- c("[M-H]-" = "M-H", "[M+H]+" = "M+H", "[M+Na]+" = "M+Na", "[M+K]+" = "M+K")
    adducts <- unname(ifelse(adducts %in% names(labels), labels[adducts], adducts))
    list(database = database[which(selected), , drop = FALSE], adducts = adducts)
}

# Reject undefined per-analyte z-scores before transforming a collective pattern.
.shinyStandardize <- function(pattern) {
    if (!pattern$n) {
        return(pattern)
    }
    for (id in pattern$metaData$idx) {
        values <- pattern$marks$intensity[pattern$marks$idx == id]
        if (length(values) < 2L || !is.finite(stats::sd(values)) || stats::sd(values) <= 0) {
            stop("Some analytes have constant or insufficient signal. Disable standardization or remove those analytes.")
        }
    }
    transformIntensity(pattern, method = "z-score")
}

# Use the public extraction and mapping APIs, then assemble portable analysis results.
.shinyAnalyze <- function(state, input, kind, progress = function(...) {
                              NULL
                          }) {
    if (!isTRUE(state$ready) || is.null(state$msData)) {
        stop("Load and initialize the data and FWHM model first.")
    }
    method <- .shinyValue(input$wMethod, "Gaussian")
    confirmed <- isTRUE(input$confirmedOnly)
    if (confirmed && length(state$verifiedMasses) == 1L && is.na(state$verifiedMasses)) {
        stop("Upload verified masses before selecting confirmed-only results.")
    }
    progress(0.1, "Extracting analyte intensities")
    if (kind == "single") {
        masses <- .shinyValue(input$mz, 788.5447)
        if (length(masses) != 1L) {
            stop("Enter one theoretical m/z value.")
        }
    } else if (kind == "batch") {
        masses <- unique(.shinyNumbers(input$mzStr))
    } else {
        masses <- NULL
    }
    if (!is.null(masses)) {
        if (!is.numeric(masses) || any(!is.finite(masses)) || any(masses <= 0) || any(masses < state$massLimits[1] | masses > state$massLimits[2])) {
            stop("Theoretical m/z values must be within the selected data's mass range.")
        }
        pattern <- batchAnalyteSearch(state$msData, state$fwhmObj,
            spwin = state$spwin, m = masses,
            wMethod = method, verifiedMasses = state$verifiedMasses, confirmedOnly = confirmed,
            cache = state$cache, verbose = FALSE
        )
    } else if (kind == "lipid") {
        if (is.null(state$lipids)) {
            stop("Load a lipid database first.")
        }
        selection <- .shinyLipidSelection(
            state$lipids, .shinyValue(input$lipidView, "class"),
            input$lipidClass, input$lipidIon, .shinyValue(input$lipidSat, "sat"), input$adducts
        )
        if (!nrow(selection$database) || !length(selection$adducts)) {
            stop("Select a lipid group and at least one adduct.")
        }
        pattern <- batchLipidSearch(state$msData, state$fwhmObj,
            spwin = state$spwin,
            sldb = selection$database, adduct = selection$adducts, wMethod = method,
            verifiedMasses = state$verifiedMasses, confirmedOnly = confirmed, cache = state$cache, verbose = FALSE
        )
    } else {
        stop("Unknown analysis type.")
    }
    if (!pattern$n) {
        stop("No analyte signal was detected for this query and confirmation setting.")
    }
    if (kind != "single" && isTRUE(input$standardize)) {
        pattern <- .shinyStandardize(pattern)
    }
    seed <- .shinyValue(input$seed, 1)
    if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) || seed < 0 || seed != floor(seed) || seed > .Machine$integer.max) {
        stop("Seed must be a non-negative integer.")
    }
    bandwidth <- if (identical(input$bandwidthMode, "auto")) {
        seq(0.5, 10)
    } else {
        .shinyValue(input$bandwidth, 2.25)
    }
    if (!is.numeric(bandwidth) || !length(bandwidth) || any(!is.finite(bandwidth)) || any(bandwidth <= 0)) {
        stop("Supply a positive bandwidth.")
    }
    progress(0.55, "Calculating the probability map")
    map <- probMap(pattern, bw = bandwidth, seed = seed, verbose = FALSE)
    progress(0.9, "Preparing image and downloads")
    settings <- state$appliedSettings
    # Export only portable scientific settings, not session/upload file paths.
    settings$profile <- settings$annotations <- NULL
    list(
        map = map, pointPattern = pattern, ionImage = spp2im(pattern, rescale = FALSE),
        fwhm = state$fwhmObj,
        provenance = list(
            source = state$sourceName, kind = kind, settings = settings,
            requestedMasses = masses, aggregation = method, confirmedOnly = confirmed,
            lipidSelection = if (kind == "lipid") {
                list(
                    mode = input$lipidView, class = input$lipidClass,
                    ion = input$lipidIon, saturation = input$lipidSat, adducts = selection$adducts
                )
            } else {
                NULL
            },
            verifiedMasses = state$verifiedMasses, modelDescription = state$modelDescription,
            versions = c(
                moleculaR = as.character(utils::packageVersion("moleculaR")),
                Cardinal = as.character(utils::packageVersion("Cardinal"))
            ),
            standardized = kind != "single" && isTRUE(input$standardize), seed = seed,
            bandwidth = unname(map$bw), acquiredPixels = .msiNumberOfPixels(state$msData)
        )
    )
}
