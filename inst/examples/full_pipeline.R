# ==============================================================================
# Example: Full featureCollapse Pipeline
# ==============================================================================
#
# This example demonstrates a complete metabolomics feature reduction workflow
# using featureCollapse's layered approach.
#
# ==============================================================================

library(featureCollapse)
library(S4Vectors)

# ==============================================================================
# 1. Create Synthetic Test Data
# ==============================================================================

set.seed(42)
n_features <- 500
n_samples <- 20

# Create feature definitions
featureDefinitions <- DataFrame(
    mzmed = c(
        # Group 1: Isotope pattern at m/z 300 (M, M+1, M+2)
        300.100, 301.103, 302.106,
        # Group 2: Adducts at RT 150 ([M+H]+, [M+Na]+, [M+K]+)
        250.150, 272.132, 288.106,
        # Group 3: Technical duplicates
        400.200, 400.201, 400.199,
        # Rest: Random features
        runif(n_features - 9, 100, 600)
    ),
    mzmin = NA, mzmax = NA,
    rtmed = c(
        # Group 1: Same RT
        rep(100, 3),
        # Group 2: Same RT  
        rep(150, 3),
        # Group 3: Same RT
        rep(200, 3),
        # Rest: Random RTs with some clustering
        c(rnorm(100, 100, 5), rnorm(100, 200, 5), runif(n_features - 209, 50, 400))
    ),
    rtmin = NA, rtmax = NA,
    npeaks = sample(3:10, n_features, replace = TRUE)
)

# Fill in min/max
featureDefinitions$mzmin <- featureDefinitions$mzmed - 0.005
featureDefinitions$mzmax <- featureDefinitions$mzmed + 0.005
featureDefinitions$rtmin <- featureDefinitions$rtmed - 2
featureDefinitions$rtmax <- featureDefinitions$rtmed + 2

rownames(featureDefinitions) <- paste0("FT", sprintf("%04d", 1:n_features))

# Create assay with correlated patterns for related features
assay <- matrix(rlnorm(n_features * n_samples, 8, 2), nrow = n_features)
colnames(assay) <- paste0("Sample", sprintf("%02d", 1:n_samples))
rownames(assay) <- rownames(featureDefinitions)

# Make isotopes correlated (features 1-3)
base_pattern <- rlnorm(n_samples, 10, 1)
assay[1, ] <- base_pattern
assay[2, ] <- base_pattern * runif(n_samples, 0.25, 0.35)  # ~30% of M
assay[3, ] <- base_pattern * runif(n_samples, 0.05, 0.10)  # ~7% of M

# Make adducts correlated (features 4-6)
adduct_pattern <- rlnorm(n_samples, 9, 1.5)
assay[4, ] <- adduct_pattern
assay[5, ] <- adduct_pattern * runif(n_samples, 0.4, 0.6)
assay[6, ] <- adduct_pattern * runif(n_samples, 0.1, 0.2)

# Make duplicates nearly identical (features 7-9)
dup_pattern <- rlnorm(n_samples, 8, 1)
assay[7, ] <- dup_pattern
assay[8, ] <- dup_pattern * runif(n_samples, 0.95, 1.05)
assay[9, ] <- dup_pattern * runif(n_samples, 0.95, 1.05)

cat("Input data:\n")
cat(sprintf("  Features: %d\n", nrow(featureDefinitions)))
cat(sprintf("  Samples:  %d\n", ncol(assay)))

# ==============================================================================
# 2. Define the Collapse Pipeline
# ==============================================================================

layers <- list(
    
    # Layer 1: Remove technical duplicates
    # These are features with nearly identical m/z and RT
    CollapseLayer(
        name = "deduplication",
        description = "Remove technical duplicate peaks",
        groupingParams = SimilarDuplicateParam(
            diffMz = 0.005,  # 5 mDa
            diffRt = 3       # 3 seconds
        ),
        collapsingParam = SumCollapsingParam()
    ),
    
    # Layer 2: Group isotope patterns
    # M, M+1, M+2, etc. at same RT
    CollapseLayer(
        name = "isotope_grouping",
        description = "Group isotope patterns",
        groupingParams = IsotopeGroupingParam(
            mzTolerance = 0.01,
            rtTolerance = 5,
            maxCharge = 2,
            maxIsotopes = 4
        ),
        collapsingParam = MonoisotopicCollapsingParam(sumIntensity = TRUE)
    ),
    
    # Layer 3: Group adducts
    # Different adducts of the same compound
    CollapseLayer(
        name = "adduct_grouping",
        description = "Group adducts of same compound",
        groupingParams = AdductGroupingParam(
            adductRules = "positive",
            mzTolerance = 0.01,
            rtTolerance = 5
        ),
        collapsingParam = PrimaryAdductCollapsingParam(
            primaryAdduct = "[M+H]+",
            sumIntensity = FALSE
        )
    ),
    
    # Layer 4: Final correlation-based grouping
    # Group remaining coeluting, correlated features
    CollapseLayer(
        name = "correlation_grouping",
        description = "Group coeluting correlated features",
        groupingParams = list(
            SimilarRtimeParam(diffRt = 10),
            AbundanceSimilarityParam(threshold = 0.85, transform = log2)
        ),
        collapsingParam = BestCorrelationCollapsingParam(
            threshold = 0.7,
            naValue = 0
        )
    )
)

# ==============================================================================
# 3. Run the Pipeline
# ==============================================================================

cat("\nRunning collapse pipeline...\n")

result <- collapseFeatureGroups(
    featureDefinitions = featureDefinitions,
    assay = assay,
    layers = layers
)

# ==============================================================================
# 4. Inspect Results
# ==============================================================================

cat("\n\n========== RESULTS ==========\n\n")
print(result)

# Get collapsed data
collapsed_fd <- featureDefinitions(result)
collapsed_assay <- assay(result)

cat("\n\nCollapsed feature definitions:\n")
print(head(collapsed_fd))

# ==============================================================================
# 5. Lineage Tracking
# ==============================================================================

cat("\n\n========== LINEAGE TRACKING ==========\n")

# Get all lineage
lin <- lineage(result)
cat(sprintf("\nTotal collapsed features: %d\n", length(lin)))

# Find features with multiple originals
multi_origin <- names(lin)[sapply(lin, length) > 1]
cat(sprintf("Features from multiple originals: %d\n", length(multi_origin)))

# Trace first multi-origin feature
if (length(multi_origin) > 0) {
    example_id <- multi_origin[1]
    cat(sprintf("\nTracing '%s':\n", example_id))
    traced <- traceLineage(result, example_id)
    print(traced[, c("mzmed", "rtmed", "npeaks")])
    
    # Get summary
    summary <- summarizeLineage(result, example_id, transform = log2)
    cat(sprintf("\nSummary for %s:\n", example_id))
    cat(sprintf("  Original features: %d\n", summary$n_original))
    cat(sprintf("  m/z range: %.3f - %.3f\n", summary$mz_range[1], summary$mz_range[2]))
    cat(sprintf("  RT range: %.1f - %.1f\n", summary$rt_range[1], summary$rt_range[2]))
    cat(sprintf("  Mean correlation: %.3f\n", summary$correlation_mean))
}

# ==============================================================================
# 6. QC Diagnostics
# ==============================================================================

cat("\n\n========== QC DIAGNOSTICS ==========\n")

# Check isotope grouping results
if ("n_isotopes" %in% colnames(collapsed_fd)) {
    cat("\nIsotope groups:\n")
    print(table(collapsed_fd$n_isotopes))
}

# Check adduct grouping results
if ("n_adducts" %in% colnames(collapsed_fd)) {
    cat("\nAdduct groups:\n")
    print(table(collapsed_fd$n_adducts))
}

# Check best correlation values
if ("best_correlation" %in% colnames(collapsed_fd)) {
    cors <- collapsed_fd$best_correlation
    cors <- cors[!is.na(cors)]
    if (length(cors) > 0) {
        cat("\nCorrelation distribution:\n")
        cat(sprintf("  Min:    %.3f\n", min(cors)))
        cat(sprintf("  Median: %.3f\n", median(cors)))
        cat(sprintf("  Max:    %.3f\n", max(cors)))
    }
}

cat("\n========== COMPLETE ==========\n")
