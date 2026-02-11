# ==============================================================================
# pipeline.R - Main Pipeline Function
# ==============================================================================

#' @rdname collapseFeatureGroups
#' @export
#' @examples
#' \dontrun{
#' # Create synthetic data
#' fd <- DataFrame(
#'     mzmed = runif(100, 100, 500),
#'     mzmin = runif(100, 99, 499),
#'     mzmax = runif(100, 101, 501),
#'     rtmed = c(rnorm(50, 100, 2), rnorm(50, 200, 2)),
#'     rtmin = runif(100, 48, 198),
#'     rtmax = runif(100, 52, 202),
#'     npeaks = sample(3:8, 100, replace = TRUE)
#' )
#' rownames(fd) <- paste0("FT", sprintf("%03d", 1:100))
#' 
#' assay <- matrix(rlnorm(100 * 10, 10, 2), nrow = 100)
#' colnames(assay) <- paste0("S", 1:10)
#' rownames(assay) <- rownames(fd)
#' 
#' # Run pipeline
#' result <- collapseFeatureGroups(
#'     featureDefinitions = fd,
#'     assay = assay,
#'     layers = list(
#'         CollapseLayer(
#'             name = "deduplication",
#'             description = "Remove technical duplicates",
#'             groupingParams = SimilarDuplicateParam(diffMz = 0.01, diffRt = 5),
#'             collapsingParam = MeanCollapsingParam()
#'         ),
#'         CollapseLayer(
#'             name = "compound_grouping",
#'             description = "Group related features",
#'             groupingParams = list(
#'                 SimilarRtimeParam(diffRt = 15),
#'                 AbundanceSimilarityParam(threshold = 0.7, transform = log2)
#'             ),
#'             collapsingParam = BestCorrelationCollapsingParam()
#'         )
#'     )
#' )
#' 
#' # Access results
#' featureDefinitions(result)
#' assay(result)
#' }
setMethod("collapseFeatureGroups", "ANY",
function(featureDefinitions, assay, layers) {
    
    # --- Input validation and coercion ---
    if (!is(featureDefinitions, "DFrame")) {
        featureDefinitions <- S4Vectors::DataFrame(as.data.frame(featureDefinitions))
    }
    if (!is.matrix(assay)) {
        assay <- as.matrix(assay)
    }
    if (nrow(featureDefinitions) != nrow(assay)) {
        stop(sprintf("Dimension mismatch: featureDefinitions has %d rows, assay has %d rows",
                     nrow(featureDefinitions), nrow(assay)))
    }
    
    # --- Store originals ---
    originalFd <- featureDefinitions
    originalAssay <- assay
    
    # --- Initialize current state ---
    currentFd <- featureDefinitions
    # Use safe assignment to add .original_idx to avoid S4Vectors size validation on large list columns
    currentFd <- .safeAssignColumn(currentFd, ".original_idx", I(as.list(seq_len(nrow(currentFd)))))
    currentAssay <- assay
    
    # --- Process layers ---
    layerHistory <- list()
    
    for (i in seq_along(layers)) {
        layer <- layers[[i]]
        
        cat(sprintf("\n══════════════════════════════════════════════════════════════\n"))
        cat(sprintf("LAYER %d: %s\n", i, layer@name))
        if (nchar(layer@description) > 0) {
            cat(sprintf("Purpose: %s\n", layer@description))
        }
        cat(sprintf("Input features: %d\n", nrow(currentFd)))
        cat(sprintf("══════════════════════════════════════════════════════════════\n"))
        
        # Reset feature_group for this layer
        currentFd$feature_group <- NULL
        
        # Apply sequential groupings
        for (j in seq_along(layer@groupingParams)) {
            gp <- layer@groupingParams[[j]]
            cat(sprintf("  [%d.%d] Grouping: %s\n", i, j, gp@name))
            
            currentFd <- groupFeatures(
                object = gp,
                featureDefinitions = currentFd,
                assay = currentAssay
            )
            
            n_groups <- length(unique(currentFd$feature_group))
            cat(sprintf("         → %d groups\n", n_groups))
        }
        
        # Collapse
        cat(sprintf("  [%d.C] Collapsing: %s\n", i, layer@collapsingParam@name))
        
        result <- collapseFeatures(
            object = layer@collapsingParam,
            featureDefinitions = currentFd,
            assay = currentAssay,
            groupCol = "feature_group"
        )
        
        # Store layer history
        layerHistory[[i]] <- list(
            name = layer@name,
            description = layer@description,
            input_n = nrow(currentFd),
            output_n = nrow(result$featureDefinitions),
            grouping_steps = sapply(layer@groupingParams, slot, "name"),
            collapse_method = layer@collapsingParam@name
        )
        
        # Update state
        currentFd <- result$featureDefinitions
        currentAssay <- result$assay
        
        cat(sprintf("  Output features: %d\n", nrow(currentFd)))
    }
    
    # --- Build lineage lookup ---
    lineage <- setNames(
        lapply(currentFd$.original_idx, function(x) if (is.list(x)) x[[1]] else x),
        rownames(currentFd)
    )
    
    # --- Clean up internal columns ---
    currentFd$.original_idx <- NULL
    
    cat(sprintf("\n══════════════════════════════════════════════════════════════\n"))
    cat(sprintf("COMPLETE: %d → %d features\n", nrow(originalFd), nrow(currentFd)))
    cat(sprintf("══════════════════════════════════════════════════════════════\n"))
    
    new("CollapsedFeatures",
        featureDefinitions = currentFd,
        assay = currentAssay,
        originalFeatureDefinitions = originalFd,
        originalAssay = originalAssay,
        layerHistory = layerHistory,
        lineage = lineage)
})
