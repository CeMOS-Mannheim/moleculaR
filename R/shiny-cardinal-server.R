# Draw the selected result view and restore panel layout after detailed plots.
.shinyPlotAnalysis <- function(result, view = "MPM") {
    if (identical(view, "image")) {
        plotImg(result$ionImage, rescale = FALSE, main = paste(
            if (result$provenance$standardized) {
                "Standardized"
            } else {
                ""
            },
            result$provenance$aggregation, "aggregated intensity"
        ))
    } else if (identical(view, "detailed")) {
        old <- graphics::par(mfrow = c(3, 2))
        on.exit(graphics::par(old))
        for (what in c("csrPointPattern", "analytePointPattern", "csrDensityImage", "analyteDensityImage", "kdeIntensitiesDistr", "MPM")) {
            graphics::plot(result$map, what = what)
        }
    } else {
        graphics::plot(result$map, what = "MPM")
    }
}

# Own one Shiny module's data lifecycle, invalidation, analysis and downloads.
.cardinalAnalysisServer <- function(id, source = c("upload", "example"), examplePath = NULL) {
    source <- match.arg(source)
    if (is.null(examplePath)) {
        examplePath <- system.file("extdata", "shiny-example", package = "moleculaR", mustWork = TRUE)
    }
    shiny::moduleServer(id, function(input, output, session) {
        # Data, caches and temporary paths belong to this module's session.
        state <- shiny::reactiveValues(
            root = .shinySessionDirectory(), ready = FALSE, busy = FALSE,
            msData = NULL, fwhmObj = NULL, spwin = NULL, result = NULL, cache = .shinyCache(),
            sourcePath = NULL, sourceName = NULL, datasetDirectory = NULL, uploadStamp = NULL,
            normalizedPath = NULL, auxiliary = list(), runs = character(), coordinateBounds = NULL,
            appliedSettings = NULL, verifiedMasses = NA_real_, massLimits = NULL, lipids = NULL,
            lipidStamp = NULL, notices = character(), message = "Load and initialize data to begin."
        )
        # Invalidate scientific state before retiring any owned backing files.
        clear <- function(removeFiles = FALSE) {
            state$ready <- FALSE
            state$msData <- state$result <- state$fwhmObj <- state$spwin <- NULL
            state$cache <- .shinyCache()
            state$appliedSettings <- state$coordinateBounds <- state$massLimits <- NULL
            state$verifiedMasses <- NA_real_
            state$lipids <- state$lipidStamp <- NULL
            if (removeFiles) {
                .shinyRemove(state$datasetDirectory, state$root)
                .shinyRemove(state$normalizedPath, state$root)
                for (aux in state$auxiliary) {
                    .shinyRemove(aux$path, state$root)
                }
                state$sourcePath <- state$datasetDirectory <- state$normalizedPath <- state$uploadStamp <- NULL
                state$auxiliary <- list()
                state$runs <- character()
            }
            state$message <- "Session data cleared. Load and initialize data to begin."
        }
        session$onSessionEnded(function() {
            shiny::isolate({
                clear()
                .shinyRemove(state$root, state$root, allowRoot = TRUE)
            })
        })
        # Serialize UI actions and retain warnings/errors for the status display.
        task <- function(title, action, initializing = FALSE) {
            if (isTRUE(state$busy)) {
                return(invisible(NULL))
            }
            state$busy <- TRUE
            state$result <- NULL
            state$notices <- character()
            on.exit(state$busy <- FALSE)
            tryCatch(withCallingHandlers(shiny::withProgress(message = title, value = 0, {
                action(function(value, detail) {
                    shiny::setProgress(value = value, detail = detail)
                })
            }), warning = function(w) {
                state$notices <- unique(c(state$notices, conditionMessage(w)))
                invokeRestart("muffleWarning")
            }), error = function(e) {
                state$result <- NULL
                if (initializing) {
                    state$ready <- FALSE
                }
                state$message <- conditionMessage(e)
            })
            invisible(NULL)
        }
        updateClasses <- function() {
            classes <- sort(unique(state$lipids$lipidGroup))
            chosen <- .shinyValue(input$lipidClass, "")
            selected <- if (chosen %in% classes) {
                chosen
            } else if ("PC(x:x)" %in% classes) {
                "PC(x:x)"
            } else {
                utils::head(classes, 1)
            }
            shiny::updateSelectInput(session, "lipidClass", choices = classes, selected = selected)
        }
        shiny::observeEvent(input$loadData,
            {
                task("Initializing Cardinal data", function(progress) {
                    .shinyInitialize(state, input, source, examplePath, progress)
                    updateClasses()
                }, initializing = TRUE)
                shiny::updateSelectInput(session, "run",
                    choices = state$runs,
                    selected = if (length(state$runs) == 1L) {
                        state$runs
                    } else {
                        input$run
                    }
                )
                if (!is.null(state$coordinateBounds) && !isTRUE(input$useRoi)) {
                    for (axis in c("x", "y")) {
                        shiny::updateNumericInput(session, paste0(axis, "Min"), value = state$coordinateBounds[[axis]][1])
                        shiny::updateNumericInput(session, paste0(axis, "Max"), value = state$coordinateBounds[[axis]][2])
                    }
                }
            },
            ignoreInit = TRUE
        )
        # Changes to data/model settings require reinitialization of backed data.
        shiny::observe({
            applied <- state$appliedSettings
            current <- .shinyDataSettings(input, state$runs)
            upload <- .shinyUploadStamp(input$imzmlFile)
            if (!is.null(applied) && (!identical(current, applied) ||
                (source == "upload" && !identical(upload, state$uploadStamp)))) {
                shiny::isolate({
                    state$ready <- FALSE
                    state$result <- NULL
                    state$cache <- .shinyCache()
                    state$message <- "Data or model settings changed. Load and initialize again."
                })
            }
        })
        # Query/map edits invalidate results while keeping initialized MSI data.
        shiny::observeEvent(
            list(
                input$mz, input$mzStr, input$wMethod, input$confirmedOnly,
                input$standardize, input$seed, input$bandwidthMode, input$bandwidth,
                input$lipidClass, input$lipidView, input$lipidIon, input$lipidSat, input$adducts
            ),
            {
                if (!is.null(state$result)) {
                    state$result <- NULL
                    state$message <- "Query or map settings changed. Generate the analysis again."
                }
            },
            ignoreInit = TRUE
        )
        shiny::observeEvent(input$lipidFile,
            {
                state$lipids <- state$lipidStamp <- state$result <- NULL
            },
            ignoreInit = TRUE,
            ignoreNULL = FALSE
        )
        shiny::observeEvent(input$loadLipids,
            {
                task("Loading lipid database", function(progress) {
                    path <- .shinyAuxiliary(state, input$lipidFile, "lipids", "tsv")
                    state$lipids <- if (is.null(path)) {
                        readRDS(file.path(
                            examplePath,
                            if (source == "example") {
                                "lipids.rds"
                            } else {
                                "swisslipids-species.rds"
                            }
                        ))
                    } else {
                        loadSwissDB(path)[, .shinyLipidColumns(), drop = FALSE]
                    }
                    state$lipidStamp <- .shinyUploadStamp(input$lipidFile)
                    updateClasses()
                    state$message <- paste("Loaded", nrow(state$lipids), "lipid species.")
                    progress(1, "Ready")
                })
            },
            ignoreInit = TRUE
        )
        analyze <- function(kind) {
            task("Calculating molecular probability map", function(progress) {
                state$result <- .shinyAnalyze(state, input, kind, progress)
                state$message <- "Analysis complete. Results and downloads reflect the current settings."
            })
        }
        shiny::observeEvent(input$renderMPM, analyze("single"), ignoreInit = TRUE)
        shiny::observeEvent(input$renderCPPM, analyze("batch"), ignoreInit = TRUE)
        shiny::observeEvent(input$renderLipids, analyze("lipid"), ignoreInit = TRUE)
        shiny::observeEvent(input$resetData, clear(removeFiles = TRUE), ignoreInit = TRUE)
        output$status <- shiny::renderUI(shiny::tags$div(class = if (state$ready) {
            "alert alert-success"
        } else {
            "alert alert-info"
        }, state$message))
        output$message <- shiny::renderText(state$message)
        output$notices <- shiny::renderText(paste(state$notices, collapse = "\n"))
        output$hasResult <- shiny::renderText(if (is.null(state$result)) {
            "no"
        } else {
            "yes"
        })
        shiny::outputOptions(output, "hasResult", suspendWhenHidden = FALSE)
        output$summary <- shiny::renderText({
            result <- state$result
            if (is.null(result)) {
                return("")
            }
            paste(
                result$provenance$aggregation, "aggregation;", result$provenance$acquiredPixels,
                "acquired pixels;", nrow(result$pointPattern$metaData), "analytes; standardization:", result$provenance$standardized
            )
        })
        output$imgs <- shiny::renderPlot(
            {
                if (!is.null(state$result)) {
                    .shinyPlotAnalysis(state$result, .shinyValue(input$plotView, "MPM"))
                } else if (state$ready) {
                    old <- graphics::par(mfrow = c(1, 2))
                    on.exit(graphics::par(old))
                    graphics::plot(state$spwin, main = "Acquired tissue window")
                    graphics::plot(state$fwhmObj)
                } else {
                    graphics::plot.new()
                    graphics::text(0.5, 0.5, "Load and initialize centroided MSI to begin.")
                }
            },
            res = 100
        )
        # Every download uses the same current analysis object as the plot.
        output$downloadRds <- shiny::downloadHandler(function() {
            "moleculaR-analysis.rds"
        }, function(file) {
            .shinySaveAnalysis(state$result, file, "rds")
        })
        output$downloadCsv <- shiny::downloadHandler(function() {
            "moleculaR-intensities.csv"
        }, function(file) {
            .shinySaveAnalysis(state$result, file, "csv")
        })
        output$downloadPng <- shiny::downloadHandler(function() {
            "moleculaR-probability-map.png"
        }, function(file) {
            .shinySaveAnalysis(state$result, file, "png")
        })
        list(state = state, save = function(file, format = "rds") {
            shiny::isolate(.shinySaveAnalysis(state$result, file, format))
        })
    })
}

# Start independent upload/example modules, or only the example module.
.cardinalAppServer <- function(input, output, session, exampleOnly = FALSE) {
    modules <- list()
    if (!exampleOnly) {
        modules$main <- .cardinalAnalysisServer("main", "upload")
    }
    modules$example <- .cardinalAnalysisServer("example", "example")
    invisible(modules)
}
