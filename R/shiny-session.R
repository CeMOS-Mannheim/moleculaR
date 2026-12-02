# Native Shiny data operations. Session paths and numeric metadata stay separate
# from the Cardinal experiment; no complete spectral matrix or legacy list is built.

# Use the UI default only when Shiny has not supplied a value.
.shinyValue <- function(value, default) {
    if (is.null(value) || !length(value)) {
        default
    } else {
        value
    }
}

# Keep extraction results in a session-local environment with no inherited bindings.
.shinyCache <- function() {
    new.env(parent = emptyenv())
}

# Mark a temporary directory so later cleanup can verify session ownership.
.shinySessionDirectory <- function() {
    root <- tempfile("moleculaR-session-", tmpdir = tempdir())
    dir.create(root)
    file.create(file.path(root, ".moleculaR-session"))
    normalizePath(root, winslash = "/", mustWork = TRUE)
}

# Resolve and verify a path inside the marked session directory before cleanup.
.shinyOwnedPath <- function(path, root, allowRoot = FALSE) {
    root <- normalizePath(root, winslash = "/", mustWork = TRUE)
    parent <- normalizePath(tempdir(), winslash = "/", mustWork = TRUE)
    path <- normalizePath(path, winslash = "/", mustWork = FALSE)
    if (!identical(dirname(root), parent) || !grepl("^moleculaR-session-", basename(root)) ||
        !file.exists(file.path(root, ".moleculaR-session")) ||
        !(startsWith(path, paste0(root, "/")) || (allowRoot && identical(path, root)))) {
        stop("Refusing cleanup outside the owned Shiny session directory.")
    }
    path
}

# Delete an owned session path; absent paths need no cleanup.
.shinyRemove <- function(path, root, allowRoot = FALSE) {
    if (is.null(path) || !length(path) || !file.exists(path)) {
        return(invisible(NULL))
    }
    target <- .shinyOwnedPath(path, root, allowRoot)
    unlink(target, recursive = isTRUE(file.info(target)$isdir))
    invisible(NULL)
}

# Stamps identify Shiny uploads, not the continued existence of their temporary
# paths. Once copied, a session can keep using a file after upload paths expire.
.shinyUploadStamp <- function(file) {
    if (is.null(file)) {
        return(NULL)
    }
    as.list(file[, intersect(c("name", "datapath", "size"), names(file)), drop = FALSE])
}

# Copy a matching imzML/ibd upload pair before Shiny retires its temporary files.
.shinyCopyPair <- function(upload, root) {
    if (!is.data.frame(upload) || nrow(upload) != 2L ||
        !all(c("name", "datapath") %in% names(upload))) {
        stop("Upload one matching imzML and ibd pair.")
    }
    extensions <- tolower(tools::file_ext(upload$name))
    if (!setequal(extensions, c("imzml", "ibd")) || anyDuplicated(extensions)) {
        stop("Upload exactly one imzML file and one ibd file.")
    }
    stems <- tolower(tools::file_path_sans_ext(basename(upload$name)))
    if (length(unique(stems)) != 1L) {
        stop("The imzML and ibd filenames must have the same stem.")
    }
    if (any(!file.exists(upload$datapath)) || any(file.info(upload$datapath)$isdir)) {
        stop("An uploaded file is unavailable; upload the pair again.")
    }
    directory <- tempfile("dataset-", tmpdir = root)
    dir.create(directory)
    paths <- file.path(directory, c("dataset.imzML", "dataset.ibd"))
    copied <- file.copy(upload$datapath[match(c("imzml", "ibd"), extensions)], paths)
    if (!all(copied)) {
        .shinyRemove(directory, root)
        stop("Could not prepare the uploaded imzML/ibd pair.")
    }
    list(
        path = paths[1], directory = directory,
        filename = basename(upload$name[extensions == "imzml"])
    )
}

# Reuse a copied profile, annotation or database file until that upload changes.
.shinyAuxiliary <- function(state, upload, role, extension) {
    if (is.null(upload)) {
        return(NULL)
    }
    if (!is.data.frame(upload) || nrow(upload) != 1L ||
        !all(c("name", "datapath") %in% names(upload)) ||
        tolower(tools::file_ext(upload$name)) != extension) {
        stop("Upload one ", extension, " file for ", role, ".")
    }
    stamp <- .shinyUploadStamp(upload)
    previous <- state$auxiliary[[role]]
    if (!is.null(previous) && identical(previous$stamp, stamp) && file.exists(previous$path)) {
        return(previous$path)
    }
    if (!file.exists(upload$datapath)) {
        stop("The uploaded ", role, " is unavailable; upload it again.")
    }
    path <- tempfile(paste0(role, "-"), tmpdir = state$root, fileext = paste0(".", extension))
    if (!file.copy(upload$datapath, path)) {
        stop("Could not copy the uploaded ", role, ".")
    }
    if (!is.null(previous)) {
        .shinyRemove(previous$path, state$root)
    }
    auxiliary <- state$auxiliary
    auxiliary[[role]] <- list(path = path, stamp = stamp)
    state$auxiliary <- auxiliary
    path
}
