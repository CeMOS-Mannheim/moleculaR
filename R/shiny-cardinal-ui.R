# Shared module for both applications. Each instance owns its experiment,
# extraction cache and files; only portable numeric results leave the session.
# Build a namespaced analysis panel shared by the upload and example workflows.
.cardinalAnalysisUi <- function(id, source = c("upload", "example")) {
    source <- match.arg(source)
    ns <- shiny::NS(id)
    shiny::sidebarLayout(
        shiny::sidebarPanel(
            width = 4,
            if (source == "upload") {
                shiny::fileInput(ns("imzmlFile"), "Centroided imzML and matching ibd",
                    multiple = TRUE,
                    accept = c(".imzML", ".imzml", ".ibd")
                )
            } else {
                shiny::helpText("Reduced centroided glioblastoma example: 32 x 32 coordinate crop. These data cannot estimate peak widths.")
            },
            shiny::checkboxInput(ns("checkBinary"), "Strict imzML binary/metadata checks", FALSE),
            shiny::selectInput(ns("run"), "Experimental run", choices = character()),
            shiny::checkboxInput(ns("useRoi"), "Select a coordinate ROI", FALSE),
            shiny::conditionalPanel(
                sprintf("input['%s']", ns("useRoi")),
                shiny::numericInput(ns("xMin"), "Minimum x", 0), shiny::numericInput(ns("xMax"), "Maximum x", 100),
                shiny::numericInput(ns("yMin"), "Minimum y", 0), shiny::numericInput(ns("yMax"), "Maximum y", 100)
            ),
            shiny::textInput(ns("pixelSpacing"), "Pixel spacing (optional x, y)", ""),
            shiny::radioButtons(ns("fwhmSource"), "FWHM source", c("Approximate instrument model" = "default", "Separate profile spectrum" = "spectrum")),
            shiny::conditionalPanel(
                sprintf("input['%s'] == 'default'", ns("fwhmSource")),
                shiny::selectInput(ns("fwhmModality"), "Instrument", c("FTICR", "TOF-reflector", "TIMS-TOF")),
                shiny::checkboxInput(ns("customMassRes"), "Custom resolving power", FALSE),
                shiny::conditionalPanel(
                    sprintf("input['%s']", ns("customMassRes")),
                    shiny::numericInput(ns("fwhmMassRes"), "Resolving power", 123000, min = 1),
                    shiny::numericInput(ns("fwhmMass"), "Reference m/z", 249, min = 0.001)
                )
            ),
            shiny::conditionalPanel(
                sprintf("input['%s'] == 'spectrum'", ns("fwhmSource")),
                shiny::fileInput(ns("spectrFile"), "Separate profile spectrum TSV (m/z, intensity)", accept = ".tsv"),
                shiny::checkboxInput(ns("profileHeader"), "TSV has a header", FALSE),
                shiny::selectInput(ns("peakMethod"), "Cardinal peak picker", c("diff", "sd", "mad", "quantile", "filter", "cwt")),
                shiny::numericInput(ns("profileSnr"), "Profile SNR threshold", 5, min = 0)
            ),
            shiny::selectInput(ns("normalization"), "Normalization", c("None" = "none", "TIC", "RMS", "median", "Internal standard" = "IS")),
            shiny::conditionalPanel(
                sprintf("input['%s'] != 'none'", ns("normalization")),
                shiny::selectInput(ns("normalizationScale"), "Normalization scale", c("Cardinal default" = "cardinal", "Unit" = "unit")),
                shiny::helpText("TIC uses only the features present in this file. Reduced data do not recover the original acquisition's full TIC.")
            ),
            shiny::conditionalPanel(
                sprintf("input['%s'] == 'IS'", ns("normalization")),
                shiny::numericInput(ns("standardMz"), "Internal standard m/z", 400, min = 0.001),
                shiny::numericInput(ns("standardTol"), "Absolute m/z tolerance", 0.01, min = 0)
            ),
            shiny::fileInput(ns("annotationFile"), "Verified masses CSV (optional mz column)", accept = ".csv"),
            shiny::helpText("Pre-filter annotations to your chosen FDR before upload. METASPACE CSVs with two metadata rows are also accepted."),
            shiny::actionButton(ns("loadData"), "Load and initialize", class = "btn-primary"),
            shiny::tags$hr(),
            shiny::selectInput(ns("wMethod"), "Intensity aggregation", c("Gaussian", "sum", "max", "mean")),
            shiny::checkboxInput(ns("confirmedOnly"), "Only annotation-confirmed results", source == "example"),
            shiny::checkboxInput(ns("standardize"), "Standardize each analyte in collective maps", TRUE),
            shiny::numericInput(ns("seed"), "Random seed", 1, min = 0, step = 1),
            shiny::selectInput(ns("bandwidthMode"), "KDE bandwidth", c("Fixed" = "fixed", "Automatic" = "auto"), selected = "fixed"),
            shiny::conditionalPanel(
                sprintf("input['%s'] == 'fixed'", ns("bandwidthMode")),
                shiny::numericInput(ns("bandwidth"), "Bandwidth", 2.25, min = 0.001)
            ),
            shiny::helpText("Bandwidth uses spatial coordinate units (pixels for a unit grid). Fixed 2.25 is a starting point; Automatic estimates it from the signal and takes longer."),
            shiny::tabsetPanel(
                shiny::tabPanel(
                    "One analyte", shiny::numericInput(ns("mz"), "Theoretical m/z", 788.5447, min = 0.001),
                    shiny::actionButton(ns("renderMPM"), "Generate MPM")
                ),
                shiny::tabPanel(
                    "Mass list", shiny::textAreaInput(ns("mzStr"), "Theoretical m/z values (comma or space separated)", "760.5851, 788.5447"),
                    shiny::actionButton(ns("renderCPPM"), "Generate CPPM")
                ),
                shiny::tabPanel(
                    "Lipids", shiny::fileInput(ns("lipidFile"), "SwissLipids species TSV (optional)", accept = ".tsv"),
                    shiny::actionButton(ns("loadLipids"), "Load lipid database"),
                    shiny::selectInput(ns("lipidView"), "Group by", c("Lipid class" = "class", "(Lyso)GPL ion" = "ion", "(Lyso)GPL saturation" = "saturation")),
                    shiny::selectInput(ns("lipidClass"), "Lipid class", choices = character()),
                    shiny::selectInput(ns("lipidIon"), "(Lyso)GPL ion", c("[M+H]+", "[M+Na]+", "[M+K]+", "[M-H]-")),
                    shiny::selectInput(ns("lipidSat"), "Saturation", c("Saturated" = "sat", "Monounsaturated" = "mono", "Diunsaturated" = "di", "Polyunsaturated" = "poly")),
                    shiny::checkboxGroupInput(ns("adducts"), "Adducts", c("[M+H]+", "[M+Na]+", "[M+K]+", "[M-H]-"), selected = c("[M+H]+", "[M+Na]+", "[M+K]+")),
                    shiny::actionButton(ns("renderLipids"), "Generate lipid CPPM")
                )
            ),
            shiny::tags$hr(), shiny::actionButton(ns("resetData"), "Clear session data")
        ),
        shiny::mainPanel(
            width = 8,
            shiny::uiOutput(ns("status")),
            shiny::tags$details(shiny::tags$summary("Data notices"), shiny::verbatimTextOutput(ns("notices"))),
            shiny::selectInput(ns("plotView"), "Display", c("Probability map" = "MPM", "Aggregated intensity image" = "image", "Diagnostic views" = "detailed")),
            shiny::plotOutput(ns("imgs"), height = "780px"), shiny::textOutput(ns("summary")),
            shiny::tags$div(style = "display:none", shiny::textOutput(ns("hasResult"))),
            shiny::conditionalPanel(
                sprintf("output['%s'] == 'yes'", ns("hasResult")),
                shiny::downloadButton(ns("downloadRds"), "Analysis RDS"), shiny::downloadButton(ns("downloadCsv"), "Intensities CSV"),
                shiny::downloadButton(ns("downloadPng"), "Probability map PNG")
            )
        )
    )
}

# Assemble the application tabs around the shared analysis panel.
.cardinalAppUi <- function(exampleOnly = FALSE) {
    if (is.null(getOption("shiny.maxRequestSize"))) {
        options(shiny.maxRequestSize = 48 * 1024^3)
    }
    tabs <- list()
    if (!exampleOnly) {
        tabs <- c(tabs, list(shiny::tabPanel("Main", .cardinalAnalysisUi("main", "upload"))))
    }
    tabs <- c(tabs, list(
        shiny::tabPanel("Example", .cardinalAnalysisUi("example", "example")),
        shiny::tabPanel("Help", shiny::tags$div(
            style = "max-width:850px;margin:30px;",
            shiny::tags$h3("Cardinal MSI analysis"),
            shiny::tags$p("Upload a matching centroided imzML/ibd pair, select one run and optional ROI, and initialize. Spectra stay file-backed; initialization never peak-picks MSI. The example is a reduced centroided crop."),
            shiny::tags$p("Choose an approximate instrument FWHM model or upload a separate profile spectrum TSV for measured widths. Never estimate widths from reduced centroided MSI."),
            shiny::tags$p("Enter theoretical masses without snapping them to an acquired peak. Choose aggregation, confirmation and map settings, then generate an MPM or collective map. Changing data or FWHM settings requires initialization again."),
            shiny::tags$p("The example includes verified annotations and a small lipid database. Main can use the packaged SwissLipids database or an uploaded species TSV. Duplicate lipid annotations remain separate analytes."),
            shiny::tags$p("Downloads contain portable maps, point intensities and provenance. RDS files do not contain the MSI experiment; the copied source and normalization files are removed when the session ends.")
        ))
    ))
    do.call(shiny::navbarPage, c(list(title = "moleculaR", header = shiny::tags$h2(style = "margin-left:20px;", "Molecular probability maps with Cardinal")), tabs))
}
