# ==============================================================================
# test-realdata.R - Tests using real-world subsetted data
# ==============================================================================

test_that("deduplication works with real data", {
    test_data <- load_test_data()
    fd <- test_data$featureDefinitions
    assay <- test_data$assay
    
    result <- collapseFeatureGroups(
        featureDefinitions = fd,
        assay = assay,
        layers = list(
            CollapseLayer(
                name = "dedup",
                description = "Remove duplicates",
                groupingParams = SimilarDuplicateParam(diffMz = 0.001, diffRt = 2),
                collapsingParam = SumCollapsingParam()
            )
        )
    )
    
    expect_s4_class(result, "CollapsedFeatures")
    expect_true(nrow(featureDefinitions(result)) <= nrow(fd))
    expect_equal(ncol(assay(result)), ncol(assay))
})

test_that("PCA collapsing works with real data", {
    test_data <- load_test_data()
    fd <- test_data$featureDefinitions
    assay <- test_data$assay
    
    result <- collapseFeatureGroups(
        featureDefinitions = fd,
        assay = assay,
        layers = list(
            CollapseLayer(
                name = "rt_grouping",
                groupingParams = SimilarRtimeParam(diffRt = 10),
                collapsingParam = PCACollapsingParam(minVariance = 0.9)
            )
        )
    )
    
    expect_s4_class(result, "CollapsedFeatures")
    expect_true("n_pca_components" %in% colnames(featureDefinitions(result)))
    expect_true("variance_explained_pc1" %in% colnames(featureDefinitions(result)))
})

test_that("multi-layer pipeline works with real data", {
    test_data <- load_test_data()
    fd <- test_data$featureDefinitions
    assay <- test_data$assay
    
    result <- collapseFeatureGroups(
        featureDefinitions = fd,
        assay = assay,
        layers = list(
            CollapseLayer(
                name = "deduplication",
                groupingParams = SimilarDuplicateParam(diffMz = 0.001, diffRt = 2),
                collapsingParam = SumCollapsingParam()
            ),
            CollapseLayer(
                name = "compound_grouping",
                groupingParams = list(
                    SimilarRtimeParam(diffRt = 10),
                    AbundanceSimilarityParam(threshold = 0.9, transform = log2)
                ),
                collapsingParam = MeanCollapsingParam()
            )
        )
    )
    
    expect_s4_class(result, "CollapsedFeatures")
    
    # Can trace lineage
    lineage_result <- traceLineage(result, featureDefinitions(result)$feature_group[1])
    expect_s4_class(lineage_result, "DataFrame")
})
