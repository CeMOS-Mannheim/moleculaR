# Small shared console/option helpers for the public mapping workflows.
.mapWorkflowFlag <- function(value, name) {
    if (!is.logical(value) || length(value) != 1L || is.na(value)) {
        stop(name, " must be TRUE or FALSE.")
    }
}

.mapWorkflowStep <- function(verbose, workflow, step, total, description) {
    if (verbose) {
        cat(sprintf("[%s %d/%d] %s\n", workflow, step, total, description))
    }
}

.mapWorkflowComplete <- function(result, verbose, workflow) {
    if (verbose) {
        cat(sprintf("[%s] Complete: %d detected analyte(s), %d mapped point(s), bandwidth %s.\n",
            workflow, nrow(result$sppMoi$metaData), result$sppMoi$n,
            format(unname(result$bw), digits = 7)))
    }
}
