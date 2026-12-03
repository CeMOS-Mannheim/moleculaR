# Bounded bandwidth sensitivity check, using current source and a fixed CSR seed.
# Rscript --vanilla docs/Cardinal-migration/benchmark-bandwidth.R [--phase7]
# Optional Phase 7 inputs are the existing portable exports, never raw spectra.
.libPaths(c(file.path(getwd(), "renv/library/cardinal-migration"), .libPaths()))
pkgload::load_all(".", quiet = TRUE)
output <- "docs/Cardinal-migration"
patterns <- list()
example <- readExampleData()
for (mass in c(760.5851, 788.5447, 810.6)) {
    patterns[[paste0("example-", mass)]] <- searchAnalyte(
        mass, getFwhm(example$fwhmObj, mass), example$msData
    )
}

# Controlled small structures and sparse detection complement real crop signals.
set.seed(12)
grid <- expand.grid(x = 1:64, y = 1:64)
signal <- 1 + 80 * exp(-((grid$x - 23)^2 + (grid$y - 31)^2) / (2 * 1.2^2)) +
    30 * exp(-((grid$x - 44)^2 + (grid$y - 39)^2) / (2 * 2.5^2))
patterns$small_structures <- ionImage2spp(matrix(signal, 64, 64))
sparse <- ifelse(runif(nrow(grid)) < 0.06 | signal > 8, signal, 0)
patterns$sparse_structures <- ionImage2spp(matrix(sparse, 64, 64))

if ("--phase7" %in% commandArgs(TRUE)) {
    path <- "renv/local/phase7/shiny-single.rds"
    full <- readRDS(path)$pointPattern
    # Centres of the left and right acquisition regions, chosen from coordinates
    # alone. Keep the original tissue window intersected with each crop.
    for (side in c("left", "right")) {
        region <- if (side == "left") full$x < stats::median(full$x) else full$x >= stats::median(full$x)
        centre <- c(stats::median(full$x[region]), stats::median(full$y[region]))
        crop <- spatstat.geom::owin(centre[1] + c(-63.5, 64.5), centre[2] + c(-63.5, 64.5))
        win <- spatstat.geom::intersect.owin(full$window, crop)
        keep <- spatstat.geom::inside.owin(full$x, full$y, win)
        patterns[[paste0("phase7-", side)]] <- analytePointPattern(
            x = full$x[keep], y = full$y[keep], win = win,
            intensity = full$marks$intensity[keep], mzVals = full$metaData$mzVals
        )
    }
}

warnings <- character()
measure <- function(pattern, bw) {
    times <- numeric(3)
    for (repeat_id in seq_along(times)) {
        invisible(gc())
        times[repeat_id] <- system.time(value <- withCallingHandlers(
            probMap(pattern, bw = bw, seed = 1, verbose = FALSE),
            warning = function(w) {
                warnings <<- c(warnings, conditionMessage(w))
                invokeRestart("muffleWarning")
            }
        ))[["elapsed"]]
    }
    list(map = value, times = times)
}
dice <- function(a, b) {
    count <- sum(a) + sum(b)
    if (count == 0) 1 else 2 * sum(a & b) / count
}
rows <- list()
for (name in names(patterns)) {
    pattern <- patterns[[name]]
    stopifnot(pattern$n >= 100)
    runs <- lapply(list(fixed2 = 2, fixed2.25 = 2.25, fixed2.5 = 2.5,
                       automatic = seq(0.5, 10)), function(bw) measure(pattern, bw))
    reference <- runs$fixed2.25$map
    for (mode in names(runs)) {
        run <- runs[[mode]]
        actual <- run$map
        inside <- is.finite(reference$rhoMoi$v) & is.finite(actual$rhoMoi$v)
        rows[[length(rows) + 1L]] <- data.frame(
            pattern = name, points = pattern$n, mode = mode, bw = unname(actual$bw),
            medianSeconds = stats::median(run$times), minSeconds = min(run$times), maxSeconds = max(run$times),
            densityCorrelationTo2.25 = stats::cor(reference$rhoMoi$v[inside], actual$rhoMoi$v[inside]),
            densityL1To2.25 = sum(abs(reference$rhoMoi$v[inside] - actual$rhoMoi$v[inside])),
            hotspotDiceTo2.25 = dice(reference$hotspotIm$v[inside] > 0, actual$hotspotIm$v[inside] > 0),
            coldspotDiceTo2.25 = dice(reference$coldspotIm$v[inside] > 0, actual$coldspotIm$v[inside] > 0),
            hotspotPixels = sum(actual$hotspotIm$v[inside] > 0),
            coldspotPixels = sum(actual$coldspotIm$v[inside] > 0)
        )
    }
    cat(name, "points", pattern$n, "automatic bw", runs$automatic$map$bw, "\n")
    flush.console()
}
result <- do.call(rbind, rows)
utils::write.csv(result, file.path(output, "bandwidth-comparison.csv"), row.names = FALSE)
capture.output(list(
    R = R.version.string, spatstat.explore = as.character(utils::packageVersion("spatstat.explore")),
    seed = 1, repeats = 3, automaticCandidates = seq(0.5, 10),
    phase7 = "--phase7" %in% commandArgs(TRUE), warnings = unique(warnings)
), file = file.path(output, "bandwidth-comparison-environment.txt"))
print(result[result$mode == "automatic", ])
