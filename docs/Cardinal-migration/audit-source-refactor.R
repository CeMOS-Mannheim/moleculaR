# Run from the repository root with Rscript --vanilla. This development audit
# compares the committed readability refactor against the validated Phase 6
# commit. Pin both ends so later features do not weaken that historical proof.
# Neither implementation is loaded and no scientific calculation is evaluated.
baselineCommit <- "f62b87a"
refactorCommit <- "cb85315"
cat("Historical readability audit:", baselineCommit, "->", refactorCommit, "\n")

isFunctionDefinition <- function(expression) {
    is.call(expression) && is.symbol(expression[[1]]) &&
        as.character(expression[[1]]) %in% c("<-", "=") &&
        length(expression) == 3 && is.call(expression[[3]]) &&
        identical(expression[[3]][[1]], as.name("function"))
}

readDefinitions <- function(files, reader) {
    definitions <- list()
    owners <- character()
    sideEffects <- list()
    for (file in files) {
        expressions <- parse(text = reader(file), keep.source = FALSE, encoding = "UTF-8")
        for (expression in expressions) {
            if (isFunctionDefinition(expression)) {
                name <- as.character(expression[[2]])
                stopifnot(is.null(definitions[[name]]))
                definitions[[name]] <- expression
                owners[name] <- file
            } else if (!is.null(expression)) {
                sideEffects <- c(sideEffects, list(expression))
            }
        }
    }
    list(definitions = definitions, owners = owners, sideEffects = sideEffects)
}

baselineFiles <- system2("git", c("ls-tree", "--name-only", baselineCommit, "R/"), stdout = TRUE)
baselineFiles <- baselineFiles[grepl("[.]R$", baselineFiles)]
stopifnot(length(baselineFiles) > 0)
baseline <- readDefinitions(baselineFiles, function(file) {
    system2("git", c("show", paste0(baselineCommit, ":", file)), stdout = TRUE)
})
refactorFiles <- system2("git", c("ls-tree", "--name-only", refactorCommit, "R/"), stdout = TRUE)
refactorFiles <- refactorFiles[grepl("[.]R$", refactorFiles)]
current <- readDefinitions(refactorFiles, function(file) {
    system2("git", c("show", paste0(refactorCommit, ":", file)), stdout = TRUE)
})
expected <- baseline$definitions

# These dispatch layers had one public caller and no independent behavior.
inlined <- c(
    normalizeIntensity = ".normalizeCardinal",
    filterPeaks = ".filterCardinalPeaks",
    searchAnalyte = ".searchCardinalAnalyte"
)
for (public in names(inlined)) {
    expected[[public]][[3]][[3]] <- expected[[inlined[[public]]]][[3]][[3]]
}

# The no-input branch still returns the approximate model. Measured input now
# continues in the public function instead of forwarding all of its arguments.
oldBody <- expected$estimateFwhm[[3]][[3]]
defaultBody <- as.call(c(list(as.name("{"), oldBody[[3]]), as.list(oldBody[[4]][[3]])[-1]))
defaultBranch <- as.call(list(
    as.name("if"),
    quote(is.null(s) && is.null(mz) && is.null(intensity)), defaultBody
))
measuredBody <- expected$.estimateNativeFwhm[[3]][[3]]
expected$estimateFwhm[[3]][[3]] <- as.call(c(list(as.name("{"), defaultBranch), as.list(measuredBody)[-1]))
removed <- c(unname(inlined), ".estimateNativeFwhm")
expected[removed] <- NULL

# Correct one misspelling and name the shared annotation reader for its use
# outside Shiny. No public names change.
renames <- c(
    .craeteEmptySpp = ".emptyAnalytePointPattern",
    .shinyAnnotations = ".readVerifiedMasses"
)
names(expected) <- vapply(names(expected), function(name) {
    if (name %in% names(renames)) renames[[name]] else name
}, "")

# Ignore source attributes and only the syntactic changes made by formatting:
# assignment spelling and redundant single-statement braces/parentheses.
# All other calls, arguments, constants and statement order must match exactly.
canonical <- function(expression) {
    if (missing(expression)) {
        return(quote(expr = ))
    }
    if (is.symbol(expression)) {
        name <- as.character(expression)
        if (name %in% names(renames)) {
            return(as.name(renames[[name]]))
        }
        return(expression)
    }
    if (is.call(expression)) {
        parts <- lapply(as.list(expression), canonical)
        operator <- if (is.symbol(parts[[1]])) as.character(parts[[1]]) else ""
        if (operator %in% c("{", "(") && length(parts) == 2L) {
            return(parts[[2]])
        }
        if (operator == "=") {
            parts[[1]] <- as.name("<-")
        }
        return(as.call(parts))
    }
    if (is.pairlist(expression)) {
        return(as.pairlist(lapply(expression, canonical)))
    }
    expression
}

stopifnot(setequal(names(expected), names(current$definitions)))
names <- names(expected)
unchanged <- vapply(names, function(name) {
    identical(canonical(expected[[name]]), canonical(current$definitions[[name]]))
}, logical(1))
originalNames <- names
for (old in names(renames)) {
    originalNames[originalNames == renames[[old]]] <- old
}
report <- data.frame(
    functionName = names,
    previousFile = unname(baseline$owners[originalNames]),
    currentFile = unname(current$owners[names]),
    parsedBodyMatches = unchanged,
    stringsAsFactors = FALSE
)
report <- report[order(report$currentFile, report$functionName), ]
utils::write.csv(report, "docs/Cardinal-migration/source-refactor-audit.csv", row.names = FALSE)

stopifnot(identical(
    lapply(baseline$sideEffects, canonical),
    lapply(current$sideEffects, canonical)
))
if (!all(unchanged)) {
    stop("Parsed source differs for: ", paste(names[!unchanged], collapse = ", "))
}

# Check all exported signatures separately; this also protects accessible
# utilities and the documented public compatibility aliases.
namespace <- parse(text = system2("git", c("show", paste0(refactorCommit, ":NAMESPACE")), stdout = TRUE))
exportNames <- function(namespace) {
    vapply(Filter(function(expression) {
        is.call(expression) && identical(expression[[1]], as.name("export"))
    }, as.list(namespace)), function(expression) as.character(expression[[2]]), "")
}
exports <- exportNames(namespace)
baselineNamespace <- parse(text = system2("git", c("show", paste0(baselineCommit, ":NAMESPACE")), stdout = TRUE))
stopifnot(setequal(exports, exportNames(baselineNamespace)))
stopifnot(all(exports %in% names(baseline$definitions)))
for (name in exports) {
    stopifnot(identical(
        baseline$definitions[[name]][[3]][[2]],
        current$definitions[[name]][[3]][[2]]
    ))
}

# The supporting tests and Shiny launchers were formatted too. Their expressions
# must remain intact, apart from the same two private helper renames.
supportFiles <- system2("git", c("ls-tree", "-r", "--name-only", baselineCommit,
    "--", "tests/testthat/", "inst/shiny/"), stdout = TRUE)
supportFiles <- supportFiles[grepl("[.]R$", supportFiles)]
for (file in supportFiles) {
    before <- parse(text = system2("git", c("show", paste0(baselineCommit, ":", file)), stdout = TRUE),
        keep.source = FALSE, encoding = "UTF-8")
    after <- parse(text = system2("git", c("show", paste0(refactorCommit, ":", file)), stdout = TRUE),
        keep.source = FALSE, encoding = "UTF-8")
    stopifnot(identical(lapply(before, canonical), lapply(after, canonical)))
}
# Preserve the scientific assets that existed at the baseline. Later dated
# database snapshots and explanatory README updates are separate reviewed work.
protectedFiles <- system2("git", c("ls-tree", "-r", "--name-only", baselineCommit,
    "--", "tests/fixtures/legacy/", "inst/extdata/"), stdout = TRUE)
protectedFiles <- protectedFiles[!grepl("(^|/)README[.]md$", protectedFiles)]
protectedChanges <- system2("git", c("diff", "--name-only", baselineCommit, "--",
    protectedFiles), stdout = TRUE)
stopifnot(length(protectedChanges) == 0L)

cat(
    length(names), "function bodies match the declared source-only refactor;",
    length(exports), "exported signatures are unchanged.\n"
)
cat(length(supportFiles), "existing test/launcher files retain their expressions; frozen assets are unchanged.\n")
