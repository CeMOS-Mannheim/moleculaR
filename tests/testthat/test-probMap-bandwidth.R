bandwidth_pattern <- function() {
    image <- matrix(1, 16, 16)
    image[5:10, 6:11] <- 20
    ionImage2spp(image)
}

expect_same_bandwidth_map <- function(actual, expected) {
    # Constructors assign time-based metadata IDs. Compare scientific values,
    # point locations/weights and domains without those bookkeeping IDs.
    values <- function(map) {
        list(
            fields = map[c("bw", "rhoMoi", "rhoCsr", "hotspotIm", "coldspotIm", "hotspotMask", "coldspotMask")],
            patterns = lapply(map[c("sppMoi", "csrMoi", "hotspotpp", "coldspotpp")], function(pattern) {
                list(x = pattern$x, y = pattern$y, intensity = pattern$marks$intensity,
                     window = pattern$window, masses = pattern$metaData$mzVals)
            })
        )
    }
    expect_identical(values(actual), values(expected))
}

test_that("the default map is exactly the explicit fixed-bandwidth map", {
    pattern <- bandwidth_pattern()
    expected <- suppressWarnings(probMap(pattern, bw = 2.25, seed = 1, verbose = FALSE))
    local_mocked_bindings(
        .bw.spAutoCorr = function(...) stop("Automatic selection was called"),
        .bw.scott.iso2 = function(...) stop("Scott selection was called")
    )
    actual <- suppressWarnings(probMap(pattern, seed = 1, verbose = FALSE))
    expect_identical(actual$bw, 2.25)
    expect_same_bandwidth_map(actual, expected)
    # An explicitly supplied scalar keeps precedence over bwMethod, as before.
    expect_same_bandwidth_map(
        suppressWarnings(probMap(pattern, bw = 2.25, bwMethod = "scott", seed = 1, verbose = FALSE)),
        expected
    )
})

test_that("automatic bandwidth requests preserve the existing scientific methods", {
    pattern <- bandwidth_pattern()
    original <- suppressWarnings(probMap(pattern, bw = seq(0.5, 10), seed = 1, verbose = FALSE))
    expect_same_bandwidth_map(
        suppressWarnings(probMap(pattern, bw = "auto", seed = 1, verbose = FALSE)), original
    )
    expect_same_bandwidth_map(
        suppressWarnings(probMap(pattern, bwMethod = "spAutoCor", seed = 1, verbose = FALSE)), original
    )
    scott <- suppressWarnings(probMap(pattern, bw = .bw.scott.iso2(pattern), seed = 1, verbose = FALSE))
    expect_same_bandwidth_map(
        suppressWarnings(probMap(pattern, bwMethod = "scott", seed = 1, verbose = FALSE)), scott
    )
    expect_same_bandwidth_map(
        suppressWarnings(probMap(pattern, bw = "auto", bwMethod = "scott", seed = 1, verbose = FALSE)), scott
    )
    expect_same_bandwidth_map(
        suppressWarnings(probMap(pattern, bw = seq(0.5, 10), bwMethod = "scott", seed = 1, verbose = FALSE)), scott
    )
})

test_that("custom bandwidth candidates and diagnostics reach the selector", {
    pattern <- bandwidth_pattern()
    candidates <- c(0.5, 1, 2, 3, 5)
    called <- FALSE
    local_mocked_bindings(.bw.spAutoCorr = function(sppMoi, bw, plot, verbose, ...) {
        called <<- TRUE
        expect_identical(sppMoi, pattern)
        expect_identical(bw, candidates)
        expect_true(plot)
        expect_false(verbose)
        expect_identical(list(...)$df, 4)
        2.25
    })
    actual <- suppressWarnings(probMap(pattern, bw = candidates, diagPlots = TRUE,
                                      seed = 1, verbose = FALSE, df = 4))
    expect_true(called)
    expect_identical(actual$bw, 2.25)
})

test_that("invalid bandwidths fail before creating a random null model", {
    pattern <- bandwidth_pattern()
    local_mocked_bindings(.createCSR = function(...) stop("Created CSR before validation"))
    for (bw in list(NULL, numeric(), NA_real_, NaN, Inf, 0, -1, TRUE,
                    c(1, NA), c(1, Inf), c(0, 1), c(2, 1), "automatic", c("auto", "auto"), list(2))) {
        expect_error(probMap(pattern, bw = bw, verbose = FALSE), "bw must")
    }
    expect_error(probMap(pattern, bw = "auto", bwMethod = "unknown"), "bwMethod must")
})
