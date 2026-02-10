# ==============================================================================
# test-basic.R - Basic functionality tests
# ==============================================================================

library(S4Vectors)

test_that("constructors create valid objects", {
    expect_s4_class(SimilarRtimeParam(10), "SimilarRtimeParam")
    expect_s4_class(SimilarMzParam(0.005), "SimilarMzParam")
    expect_s4_class(SimilarDuplicateParam(0.005, 10), "SimilarDuplicateParam")
    expect_s4_class(AbundanceSimilarityParam(0.7), "AbundanceSimilarityParam")
    expect_s4_class(SumCollapsingParam(), "SumCollapsingParam")
    expect_s4_class(MeanCollapsingParam(), "MeanCollapsingParam")
    expect_s4_class(MaxCollapsingParam(), "MaxCollapsingParam")
    expect_s4_class(BestCorrelationCollapsingParam(), "BestCorrelationCollapsingParam")
})

test_that("CollapseLayer validates inputs", {
    layer <- CollapseLayer(
        name = "test",
        groupingParams = SimilarRtimeParam(10),
        collapsingParam = SumCollapsingParam()
    )
    expect_s4_class(layer, "CollapseLayer")
    expect_equal(layer@name, "test")
})

test_that("default adduct rules are valid", {
    pos <- defaultAdductRules("positive")
    neg <- defaultAdductRules("negative")
    
    expect_true(all(c("name", "nmol", "charge", "massdiff") %in% names(pos)))
    expect_true(all(c("name", "nmol", "charge", "massdiff") %in% names(neg)))
    expect_true(nrow(pos) > 0)
    expect_true(nrow(neg) > 0)
})

test_that("basic pipeline works", {
    # Create test data
    set.seed(42)
    n <- 100
    fd <- DataFrame(
        mzmed = runif(n, 100, 500),
        mzmin = runif(n, 99, 499),
        mzmax = runif(n, 101, 501),
        rtmed = c(rnorm(50, 100, 2), rnorm(50, 200, 2)),
        rtmin = runif(n, 48, 198),
        rtmax = runif(n, 52, 202),
        npeaks = sample(3:8, n, replace = TRUE)
    )
    rownames(fd) <- paste0("FT", sprintf("%03d", 1:n))
    
    assay <- matrix(rlnorm(n * 10, 10, 2), nrow = n)
    colnames(assay) <- paste0("S", 1:10)
    rownames(assay) <- rownames(fd)
    
    # Run pipeline
    result <- collapseFeatureGroups(
        featureDefinitions = fd,
        assay = assay,
        layers = list(
            CollapseLayer(
                name = "test_layer",
                groupingParams = SimilarRtimeParam(5),
                collapsingParam = MeanCollapsingParam()
            )
        )
    )
    
    # Check result
    expect_s4_class(result, "CollapsedFeatures")
    expect_true(nrow(featureDefinitions(result)) <= n)
    expect_equal(ncol(assay(result)), 10)
    expect_true(length(lineage(result)) > 0)
})

test_that("lineage tracking works", {
    set.seed(42)
    n <- 50
    fd <- DataFrame(
        mzmed = runif(n, 100, 500),
        mzmin = runif(n, 99, 499),
        mzmax = runif(n, 101, 501),
        rtmed = rep(c(100, 200), each = 25),  # Two tight RT clusters
        rtmin = runif(n, 48, 198),
        rtmax = runif(n, 52, 202),
        npeaks = sample(3:8, n, replace = TRUE)
    )
    rownames(fd) <- paste0("FT", sprintf("%03d", 1:n))
    
    assay <- matrix(rlnorm(n * 10, 10, 2), nrow = n)
    colnames(assay) <- paste0("S", 1:10)
    rownames(assay) <- rownames(fd)
    
    result <- collapseFeatureGroups(
        featureDefinitions = fd,
        assay = assay,
        layers = list(
            CollapseLayer(
                name = "test",
                groupingParams = SimilarRtimeParam(2),
                collapsingParam = SumCollapsingParam()
            )
        )
    )
    
    # Check lineage
    lin <- lineage(result)
    expect_true(length(lin) > 0)
    
    # Trace first feature
    first_id <- names(lin)[1]
    traced <- traceLineage(result, first_id)
    expect_s4_class(traced, "DFrame")
    expect_true(nrow(traced) >= 1)
})

test_that("grouping methods work", {
    set.seed(42)
    n <- 20
    fd <- DataFrame(
        mzmed = c(rep(100, 5), rep(200, 5), runif(10, 300, 400)),
        rtmed = c(rep(100, 10), runif(10, 200, 300)),
        mzmin = runif(n, 99, 399),
        mzmax = runif(n, 101, 401),
        rtmin = runif(n, 99, 299),
        rtmax = runif(n, 101, 301),
        npeaks = rep(5, n)
    )
    
    # Test SimilarMzParam
    fd_mz <- groupFeatures(SimilarMzParam(1), fd)
    expect_true("feature_group" %in% colnames(fd_mz))
    
    # Test SimilarRtimeParam
    fd_rt <- groupFeatures(SimilarRtimeParam(5), fd)
    expect_true("feature_group" %in% colnames(fd_rt))
})
