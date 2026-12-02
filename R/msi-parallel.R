# A custom project library may exist only in the parent's .libPaths(). Snow
# needs its dependencies before it can receive exported functions. Expose those
# paths during startup only, then restore the caller's environment exactly.
.msiStartBackend <- function(BPPARAM) {
    previous <- Sys.getenv("R_LIBS", unset = NA_character_)
    previousAutoload <- Sys.getenv("RENV_CONFIG_AUTOLOADER_ENABLED", unset = NA_character_)
    on.exit(if (is.na(previous)) {
        Sys.unsetenv("R_LIBS")
    } else {
        Sys.setenv(R_LIBS = previous)
    })
    on.exit(if (is.na(previousAutoload)) {
        Sys.unsetenv("RENV_CONFIG_AUTOLOADER_ENABLED")
    } else {
        Sys.setenv(RENV_CONFIG_AUTOLOADER_ENABLED = previousAutoload)
    }, add = TRUE)
    Sys.setenv(R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))
    # A worker launched in the project directory must not reactivate an older
    # project library after inheriting the caller's validated runtime paths.
    Sys.setenv(RENV_CONFIG_AUTOLOADER_ENABLED = "FALSE")
    BiocParallel::bpstart(BPPARAM)
}

# Shared backend selection for extraction, normalization and FWHM estimation.

# Choose serial or Snow execution; an explicit caller backend owns its settings.
.msiBatchBackend <- function(numCores, BPPARAM) {
    if (!is.numeric(numCores) || length(numCores) != 1L || !is.finite(numCores) ||
        numCores < 1 || numCores != floor(numCores)) {
        stop("numCores must be a positive integer.")
    }
    if (!is.null(BPPARAM)) {
        if (!methods::is(BPPARAM, "BiocParallelParam")) {
            stop("BPPARAM must be a BiocParallelParam object.")
        }
        if (numCores != 1L) {
            stop("Specify either numCores > 1 or BPPARAM, not both.")
        }
        return(BPPARAM)
    }
    if (numCores == 1L) {
        BiocParallel::SerialParam()
    } else {
        BiocParallel::SnowParam(workers = numCores, progressbar = FALSE)
    }
}
