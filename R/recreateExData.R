#' Export a portable native example dataset
#'
#' Prepare a dataset for examples or other MSI workflows. No global alignment,
#' frequency filter or normalization is performed implicitly.
#' @param pathToImzml Path to a known-centroided imzML/ibd pair.
#' @param pathToSingleSpctr Optional separate profile TSV for measured FWHM.
#'   NULL uses the preserved default FTICR model.
#' @param pathToSldb Optional species TSV; NULL uses packaged lipid metadata.
#' @param pathToMtspc Optional annotation CSV with mz (METASPACE exports accepted).
#' @param shrink Logical; retain annotation mass windows using [shrinkData()].
#' @param saveTo Existing output directory. Existing example files are refused.
#' @param header Logical; whether the separate profile TSV has a header.
#' @return Invisibly, a list with imzML and metadata paths. The imzML/ibd pair
#'   and example-metadata.rds together form a portable dataset. The metadata file
#'   contains the FWHM model, annotation masses, species table and provenance;
#'   it contains no live Cardinal object or temporary input path.
#' @seealso [readExampleData()], [readMsi()]
#' @export
recreateExData <- function(pathToImzml, pathToSingleSpctr = NULL,
                           pathToSldb = NULL, pathToMtspc = NULL,
                           shrink = TRUE, saveTo = getwd(), header = FALSE) {
    if (!is.character(saveTo) || length(saveTo) != 1L || is.na(saveTo) || !dir.exists(saveTo)) {
        stop("saveTo must be an existing directory.")
    }
    if (!is.logical(shrink) || length(shrink) != 1L || is.na(shrink)) {
        stop("shrink must be TRUE or FALSE.")
    }
    targets <- file.path(saveTo, c("example.imzML", "example.ibd", "example-metadata.rds"))
    # The writer can also emit run/pixel metadata sidecars. Use a private staging
    # directory and refuse any destination collision before publishing files.
    if (any(file.exists(targets))) {
        stop("Example output already exists.")
    }
    data <- readMsi(pathToImzml, verbose = FALSE)
    .msiValidate(data, extraction = TRUE)
    model <- if (is.null(pathToSingleSpctr)) {
        useDefaultFwhm()
    } else {
        suppressMessages(estimateFwhm(readSingleSpect(pathToSingleSpctr, header = header), peakSampling = .Machine$integer.max))
    }
    lipidPath <- system.file("extdata", "shiny-example", "swisslipids-species.rds", package = "moleculaR", mustWork = TRUE)
    lipids <- if (is.null(pathToSldb)) {
        readRDS(lipidPath)
    } else {
        loadSwissDB(pathToSldb)
    }
    if (is.null(pathToMtspc)) {
        pathToMtspc <- system.file("extdata", "shiny-example", "annotations.csv", package = "moleculaR", mustWork = TRUE)
    }
    masses <- .readVerifiedMasses(pathToMtspc)
    staging <- tempfile("moleculaR-example-", tmpdir = saveTo)
    dir.create(staging)
    staging <- normalizePath(staging, winslash = "/", mustWork = TRUE)
    parent <- normalizePath(saveTo, winslash = "/", mustWork = TRUE)
    on.exit(
        {
            if (identical(dirname(staging), parent) &&
                startsWith(basename(staging), "moleculaR-example-")) {
                unlink(staging, recursive = TRUE)
            }
        },
        add = TRUE
    )
    if (shrink) {
        data <- shrinkData(data, masses, model, outfile = file.path(staging, "selected"))
    }
    Cardinal::writeMSIData(data,
        file = file.path(staging, "example.imzML"), bundle = FALSE,
        intensity.type = "float64", verbose = FALSE, BPPARAM = BiocParallel::SerialParam()
    )
    saveRDS(
        list(
            fwhmObj = model, verifiedMasses = masses, sldb = lipids,
            provenance = list(
                source = basename(pathToImzml), centroided = TRUE, shrunk = shrink,
                widthSource = if (is.null(pathToSingleSpctr)) {
                    "default FTICR"
                } else {
                    basename(pathToSingleSpctr)
                },
                selection = "inclusive three-sigma intervals; no automatic alignment or filtering"
            )
        ),
        file.path(staging, "example-metadata.rds")
    )
    files <- list.files(staging, full.names = TRUE)
    files <- files[!grepl("selected[.](mz|intensity)[.]bin$|[.]log$", files)]
    destination <- file.path(saveTo, basename(files))
    if (any(file.exists(destination))) {
        stop("Example metadata sidecar already exists.")
    }
    published <- character()
    complete <- FALSE
    on.exit(if (!complete) {
        unlink(published)
    }, add = TRUE)
    for (i in seq_along(files)) {
        if (!file.copy(files[i], destination[i], overwrite = FALSE)) {
            stop("Could not publish example files.")
        }
        published <- c(published, destination[i])
    }
    # Verify the exported pair before its temporary spectral backing is removed.
    .msiValidate(readMsi(targets[1], verbose = FALSE), extraction = TRUE)
    complete <- TRUE
    invisible(list(imzML = targets[1], metadata = targets[3]))
}
