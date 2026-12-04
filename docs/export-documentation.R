# Export current source help and evaluated vignettes as a portable Markdown tree.
# Run from the repository root:
#   Rscript --vanilla docs/export-documentation.R
# Requires the development library, pkgload, rmarkdown, knitr and Pandoc.
# This reads the checkout, not a possibly older installed moleculaR package.
.libPaths(c(file.path(getwd(), "renv/library/cardinal-migration"), .libPaths()))
Sys.setenv(RENV_CONFIG_AUTOLOADER_ENABLED = "FALSE")
pkgload::load_all(".", quiet = TRUE)
if (!rmarkdown::pandoc_available()) stop("Pandoc is required for Markdown export.")

root <- normalizePath(".", winslash = "/")
destination <- file.path(root, "docs/moleculaR_doc_export")
dir.create(destination, recursive = TRUE, showWarnings = FALSE)
for (directory in c("reference", "vignettes")) {
    dir.create(file.path(destination, directory), showWarnings = FALSE)
}
scratch <- tempfile("moleculaR-doc-export-")
dir.create(scratch)

write_utf8 <- function(lines, path) {
    writeLines(enc2utf8(lines), path, useBytes = TRUE)
}
rd_files <- sort(list.files("man", pattern = "[.]Rd$", full.names = TRUE))
rd <- lapply(rd_files, tools::parse_Rd)
rd_field <- function(doc, tag) {
    nodes <- Filter(function(node) identical(attr(node, "Rd_tag"), tag), doc)
    vapply(nodes, function(node) trimws(paste(unlist(node), collapse = "")), character(1))
}
topics <- vapply(rd, function(doc) rd_field(doc, "\\name"), character(1))
titles <- vapply(rd, function(doc) rd_field(doc, "\\title"), character(1))
aliases <- lapply(rd, rd_field, tag = "\\alias")
outputs <- paste0(tools::file_path_sans_ext(basename(rd_files)), ".md")
alias_map <- setNames(rep(outputs, lengths(aliases)), unlist(aliases))
help_links <- c(alias_map, tools::findHTMLlinks(pkgDir = "", level = 1:3))
manifest <- data.frame(source = character(), output = character(), source_md5 = character())
record <- function(source, output) {
    manifest <<- rbind(manifest, data.frame(source = source, output = output,
        source_md5 = unname(tools::md5sum(source))))
}

for (i in seq_along(rd)) {
    html <- file.path(scratch, paste0(i, ".html"))
    # R's renderer handles Rd conditionals, lists, equations, tables, code and
    # examples. Pandoc converts that structure rather than stripping Rd syntax.
    tools::Rd2HTML(rd[[i]], out = html, package = "moleculaR",
        Links = help_links, no_links = FALSE)
    html_lines <- readLines(html, warn = FALSE, encoding = "UTF-8")
    # Drop only R's navigation/header table and version footer, preserving the
    # actual topic title and all help sections.
    html_text <- paste(html_lines, collapse = "\n")
    html_text <- sub('(?s)<table[^>]*>.*?</table>', '', html_text, perl = TRUE)
    html_text <- sub('(?s)<hr\\s*/?>\\s*<div style="text-align: center;">.*?</div>', '',
        html_text, perl = TRUE)
    write_utf8(html_text, html)
    output <- file.path(destination, "reference", outputs[i])
    rmarkdown::pandoc_convert(html, from = "html", to = "gfm", output = output,
        options = c("--wrap=none", "--markdown-headings=atx"))
    lines <- readLines(output, warn = FALSE, encoding = "UTF-8")
    # Resolve links by alias, since a help alias need not equal its file name.
    external <- unique(unlist(regmatches(lines,
        gregexpr("[.][.]/[.][.]/[^/ )]+/(html|help)/[^ )]+[.]html", lines))))
    for (link in external) {
        parts <- strsplit(link, "/", fixed = TRUE)[[1]]
        package <- parts[3]
        topic <- sub("[.]html$", "", parts[5])
        if (package == "moleculaR" && topic %in% names(alias_map)) {
            target <- alias_map[[topic]]
        } else if (package %in% c("base", "stats", "graphics", "grDevices", "utils", "methods", "tools")) {
            target <- paste0("https://stat.ethz.ch/R-manual/R-devel/library/", package,
                "/html/", topic, ".html")
        } else {
            desc <- utils::packageDescription(package)
            repository <- if (!is.null(desc$biocViews)) "bioc" else "cran"
            target <- paste0("https://rdrr.io/", repository, "/", package, "/man/", topic, ".html")
        }
        lines <- gsub(link, target, lines, fixed = TRUE)
    }
    write_utf8(c(paste0("# ", topics[i], ": ", titles[i]), "",
        paste0("Source: `", rd_files[i], "` | Package: moleculaR ",
            utils::packageVersion("moleculaR")), "", lines), output)
    record(rd_files[i], paste0("reference/", outputs[i]))
}

# Only current package vignette sources are authoritative. Backups (.orig),
# ignored experiments and the 'old versions' archive are intentionally excluded.
vignettes <- sort(list.files("vignettes", pattern = "[.]Rmd$", full.names = TRUE))
for (source in vignettes) {
    stem <- tools::file_path_sans_ext(basename(source))
    message("Rendering vignette: ", source)
    # Render in a temporary directory, including plot assets, to avoid touching
    # the source vignette or existing precompiled HTML/figures.
    rendered <- rmarkdown::render(normalizePath(source, winslash = "/"),
        output_format = rmarkdown::md_document(variant = "gfm", preserve_yaml = FALSE),
        output_file = paste0(stem, ".md"), output_dir = scratch,
        intermediates_dir = scratch, knit_root_dir = root,
        envir = new.env(parent = globalenv()), quiet = TRUE)
    target <- file.path(destination, "vignettes", basename(rendered))
    lines <- readLines(rendered, warn = FALSE, encoding = "UTF-8")
    lines <- gsub(paste0(normalizePath(scratch, winslash = "/"), "/"), "", lines,
        fixed = TRUE)
    write_utf8(c(paste0("# ", stem), "",
        paste0("Source: `", source, "` | Evaluated against moleculaR ",
            utils::packageVersion("moleculaR")), "", lines), target)
    assets <- file.path(scratch, paste0(stem, "_files"))
    if (dir.exists(assets) && !file.copy(assets, file.path(destination, "vignettes"),
        recursive = TRUE, overwrite = TRUE)) {
        stop("Could not copy vignette assets: ", assets)
    }
    record(source, paste0("vignettes/", basename(rendered)))
}

exports <- getNamespaceExports("moleculaR")
# S3 methods have help aliases such as plot.molProbMap; list them even when
# dispatch registers them without exporting a separate function name.
missing <- setdiff(exports, names(alias_map))
if (length(missing)) stop("Exported names without help: ", paste(missing, collapse = ", "))

index <- c("# moleculaR documentation for projects and AI agents", "",
    paste0("Source package version: **", utils::packageVersion("moleculaR"), "**."), "",
    "Copy this entire directory into a project to retain relative links and vignette figures. No R installation is needed to read the exported Markdown.", "",
    "Start with the walkthrough, then consult the relevant function reference for arguments, defaults, return values, restrictions and examples. The reference includes every current help topic, including package-level documentation, S3 methods, internal helpers and compatibility APIs. A topic being documented does not make it an exported public API; the table below identifies exports.", "",
    "These files reproduce the source documentation; they are not an independent specification or proof that every edge case is documented. When executing analyses, match the installed package version to this snapshot. Inspect function details before assuming that older compatibility names preserve their historical data representations.", "",
    "## Vignettes", "",
    paste0("- [", tools::file_path_sans_ext(basename(vignettes)), "](vignettes/",
        tools::file_path_sans_ext(basename(vignettes)), ".md)"), "",
    "The vignette was evaluated during export. Its output and figures are included; chunks marked eval=FALSE remain illustrative code and were not executed. Older archived vignettes and backup sources are excluded to avoid mixing historical and current behavior.", "",
    "## Function and package reference", "",
    "| Topic | Help aliases | Exported aliases |",
    "| --- | --- | --- |")
for (i in seq_along(topics)) {
    exported <- intersect(aliases[[i]], exports)
    index <- c(index, paste0("| [", topics[i], "](reference/", outputs[i], ") | ",
        paste0("`", aliases[[i]], "`", collapse = ", "), " | ",
        if (length(exported)) paste0("`", exported, "`", collapse = ", ") else "(none)", " |"))
}
index <- c(index, "", "## Provenance and regeneration", "",
    "Generated from the checkout's man/*.Rd and current vignettes/*.Rmd. See [manifest.csv](manifest.csv) for source paths, source MD5 hashes and output paths, and [environment.txt](environment.txt) for the rendering environment. External package help links require internet access; local moleculaR help links stay within this directory.", "",
    "From the repository root, regenerate source help after code/documentation changes, then rebuild this export:", "",
    "```sh", "Rscript --vanilla docs/Cardinal-migration/document-package.R",
    "Rscript --vanilla docs/export-documentation.R", "```", "",
    "Do not edit generated Markdown directly. Regeneration requires the package dependencies, pkgload, rmarkdown, knitr and Pandoc. It evaluates the current vignettes and copies their figure assets.")
write_utf8(index, file.path(destination, "README.md"))
utils::write.csv(manifest, file.path(destination, "manifest.csv"), row.names = FALSE)
write_utf8(c(capture.output(utils::sessionInfo()), "",
    paste("Pandoc:", rmarkdown::pandoc_version())), file.path(destination, "environment.txt"))

# Check portable links after writing both help and vignette assets. Ignore
# remote URLs and intra-document anchors; every other target must travel with
# this directory. This also catches accidentally retained R HTML navigation.
markdown <- list.files(destination, pattern = "[.]md$", full.names = TRUE, recursive = TRUE)
local_links <- 0L
for (file in markdown) {
    content <- readLines(file, warn = FALSE, encoding = "UTF-8")
    matches <- unlist(regmatches(content, gregexpr("\\]\\([^ )]+\\)", content)))
    targets <- sub("^\\]\\((.*)\\)$", "\\1", matches)
    targets <- targets[!grepl("^(https?://|mailto:|#)", targets)]
    targets <- utils::URLdecode(sub("#.*$", "", targets))
    absent <- targets[!file.exists(file.path(dirname(file), targets))]
    if (length(absent)) stop("Broken local links in ", file, ": ", paste(absent, collapse = ", "))
    local_links <- local_links + length(targets)
}
write_utf8(c(paste("Help topics:", length(rd)),
    paste("Documented help aliases:", length(unique(unlist(aliases)))),
    paste("Namespace exports covered:", length(exports)),
    paste("Evaluated current vignettes:", length(vignettes)),
    paste("Markdown files:", length(markdown)),
    paste("Local links and image references checked:", local_links),
    "Broken local links: 0",
    "Source hashes: manifest.csv",
    "Validation: PASS"), file.path(destination, "validation.txt"))
message("Exported ", length(rd), " help topics and ", length(vignettes), " vignette(s) to ", destination)
