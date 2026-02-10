# ==============================================================================
# collapsing-methods.R - Collapsing Method Implementations
# ==============================================================================

#' @rdname collapseFeatures
#' @export
setMethod("collapseFeatures", "SumCollapsingParam",
function(object, featureDefinitions, assay, groupCol) {
    groups <- featureDefinitions[[groupCol]]
    group_idx <- .getGroupIndices(groups)
    
    collapsed_assay <- .collapseAssaySum(assay, group_idx)
    collapsed_fd <- .collapseMetadata(featureDefinitions, group_idx)
    
    list(featureDefinitions = collapsed_fd, assay = collapsed_assay)
})

#' @rdname collapseFeatures
#' @export
setMethod("collapseFeatures", "MeanCollapsingParam",
function(object, featureDefinitions, assay, groupCol) {
    groups <- featureDefinitions[[groupCol]]
    group_idx <- .getGroupIndices(groups)
    
    collapsed_assay <- .collapseAssayMean(assay, group_idx)
    collapsed_fd <- .collapseMetadata(featureDefinitions, group_idx)
    
    list(featureDefinitions = collapsed_fd, assay = collapsed_assay)
})

#' @rdname collapseFeatures
#' @export
setMethod("collapseFeatures", "MaxCollapsingParam",
function(object, featureDefinitions, assay, groupCol) {
    groups <- featureDefinitions[[groupCol]]
    group_idx <- .getGroupIndices(groups)
    
    result <- .collapseAssayMax(assay, group_idx)
    collapsed_fd <- .collapseMetadata(featureDefinitions, group_idx, result$selected_idx)
    
    list(featureDefinitions = collapsed_fd, assay = result$assay)
})

#' @rdname collapseFeatures
#' @export
setMethod("collapseFeatures", "BestCorrelationCollapsingParam",
function(object, featureDefinitions, assay, groupCol) {
    groups <- featureDefinitions[[groupCol]]
    group_idx <- .getGroupIndices(groups)
    
    result <- .collapseAssayBestCor(assay, group_idx, object@threshold, object@naValue)
    collapsed_fd <- .collapseMetadata(featureDefinitions, group_idx, result$selected_idx)
    
    collapsed_fd$best_correlation <- result$best_correlation
    
    list(featureDefinitions = collapsed_fd, assay = result$assay)
})

#' @rdname collapseFeatures
#' @export
setMethod("collapseFeatures", "PCACollapsingParam",
function(object, featureDefinitions, assay, groupCol) {
    
    groups <- featureDefinitions[[groupCol]]
    group_idx <- .getGroupIndices(groups)
    unique_groups <- names(group_idx)
    
    result <- .collapseAssayPCA(
        assay = assay,
        group_idx = group_idx,
        nComponents = object@nComponents,
        scale = object@scale,
        minVariance = object@minVariance,
        naValue = object@naValue
    )
    
    collapsed_fd <- .collapseMetadata(featureDefinitions, group_idx, result$selected_idx)
    
    # Add PCA-specific info
    collapsed_fd$n_pca_components <- sapply(unique_groups, function(g) result$pca_info[[g]]$n_components)
    collapsed_fd$variance_explained_pc1 <- sapply(unique_groups, function(g) {
        ve <- result$pca_info[[g]]$variance_explained
        if (length(ve) > 0 && !is.na(ve[1])) ve[1] else NA
    })
    collapsed_fd$cum_variance_explained <- sapply(unique_groups, function(g) {
        result$pca_info[[g]]$cum_variance
    })
    
    # Handle multiple components - expand rows to match PCA components
    if (any(result$n_components > 1)) {
        # Convert to data.frame for easier manipulation
        collapsed_df <- as.data.frame(collapsed_fd)
        
        expanded_list <- lapply(unique_groups, function(g) {
            n <- result$n_components[[g]]
            if (n == 1) {
                df <- collapsed_df[g, , drop = FALSE]
                df$pc_number <- 1L
                df$variance_explained <- result$pca_info[[g]]$variance_explained[1]
                return(df)
            } else {
                # Replicate the row n times
                df <- collapsed_df[rep(match(g, rownames(collapsed_df)), n), , drop = FALSE]
                rownames(df) <- paste0(g, "_PC", 1:n)
                df$pc_number <- 1:n
                df$variance_explained <- result$pca_info[[g]]$variance_explained
                return(df)
            }
        })
        collapsed_df <- do.call(rbind, expanded_list)
        collapsed_fd <- DataFrame(collapsed_df)
    } else {
        collapsed_fd$pc_number <- 1L
        collapsed_fd$variance_explained <- sapply(unique_groups, function(g) {
            ve <- result$pca_info[[g]]$variance_explained[1]
            if (is.null(ve) || length(ve) == 0) NA else ve
        })
    }
    
    rownames(collapsed_fd) <- rownames(result$assay)
    
    list(featureDefinitions = collapsed_fd, assay = result$assay)
})

#' @rdname collapseFeatures
#' @export
setMethod("collapseFeatures", "MonoisotopicCollapsingParam",
function(object, featureDefinitions, assay, groupCol) {
    
    groups <- featureDefinitions[[groupCol]]
    group_idx <- .getGroupIndices(groups)
    unique_groups <- names(group_idx)
    
    # Select monoisotopic (lowest m/z) per group
    selected_idx <- lapply(unique_groups, function(g) {
        idx <- group_idx[[g]]
        if (length(idx) == 1) return(idx)
        
        mz_vals <- featureDefinitions$mzmed[idx]
        mono_idx <- idx[which.min(mz_vals)]
        mono_idx
    })
    names(selected_idx) <- unique_groups
    
    # Collapse assay
    if (object@sumIntensity) {
        collapsed_assay <- .collapseAssaySum(assay, group_idx)
    } else {
        sel_vec <- unlist(selected_idx)
        collapsed_assay <- assay[sel_vec, , drop = FALSE]
        rownames(collapsed_assay) <- unique_groups
    }
    
    collapsed_fd <- .collapseMetadata(featureDefinitions, group_idx, selected_idx)
    
    # Add isotope info
    collapsed_fd$n_isotopes <- sapply(unique_groups, function(g) length(group_idx[[g]]))
    collapsed_fd$isotope_mzs <- sapply(unique_groups, function(g) {
        idx <- group_idx[[g]]
        paste(round(featureDefinitions$mzmed[idx], 4), collapse = ";")
    })
    
    list(featureDefinitions = collapsed_fd, assay = collapsed_assay)
})

#' @rdname collapseFeatures
#' @export
setMethod("collapseFeatures", "PrimaryAdductCollapsingParam",
function(object, featureDefinitions, assay, groupCol) {
    
    groups <- featureDefinitions[[groupCol]]
    group_idx <- .getGroupIndices(groups)
    unique_groups <- names(group_idx)
    
    # Get annotations
    annotations <- if ("adduct_annotation" %in% colnames(featureDefinitions)) {
        featureDefinitions$adduct_annotation
    } else {
        rep(NA_character_, nrow(featureDefinitions))
    }
    
    # Select primary adduct or highest intensity per group
    selected_idx <- lapply(unique_groups, function(g) {
        idx <- group_idx[[g]]
        if (length(idx) == 1) return(idx)
        
        annot <- annotations[idx]
        primary_match <- which(grepl(object@primaryAdduct, annot, fixed = TRUE))
        
        if (length(primary_match) > 0) {
            return(idx[primary_match[1]])
        } else {
            intensities <- rowSums(assay[idx, , drop = FALSE], na.rm = TRUE)
            return(idx[which.max(intensities)])
        }
    })
    names(selected_idx) <- unique_groups
    
    # Collapse assay
    if (object@sumIntensity) {
        collapsed_assay <- .collapseAssaySum(assay, group_idx)
    } else {
        sel_vec <- unlist(selected_idx)
        collapsed_assay <- assay[sel_vec, , drop = FALSE]
        rownames(collapsed_assay) <- unique_groups
    }
    
    collapsed_fd <- .collapseMetadata(featureDefinitions, group_idx, selected_idx)
    
    # Add adduct group info
    collapsed_fd$n_adducts <- sapply(unique_groups, function(g) length(group_idx[[g]]))
    collapsed_fd$adduct_types <- sapply(unique_groups, function(g) {
        idx <- group_idx[[g]]
        annots <- annotations[idx]
        annots <- annots[!is.na(annots) & annots != ""]
        if (length(annots) == 0) NA_character_
        else paste(unique(annots), collapse = ";")
    })
    
    list(featureDefinitions = collapsed_fd, assay = collapsed_assay)
})

#' @rdname collapseFeatures
#' @export
setMethod("collapseFeatures", "FilterSingletonsParam",
function(object, featureDefinitions, assay, groupCol) {
    
    groups <- featureDefinitions[[groupCol]]
    group_counts <- table(groups)
    
    keep_groups <- names(group_counts)[group_counts >= object@minGroupSize]
    keep_idx <- groups %in% keep_groups
    
    n_removed <- sum(!keep_idx)
    message(sprintf("Filtering: keeping %d features, removing %d (group size < %d)",
                    sum(keep_idx), n_removed, object@minGroupSize))
    
    filtered_fd <- featureDefinitions[keep_idx, ]
    filtered_assay <- assay[keep_idx, , drop = FALSE]
    
    filtered_fd$feature_group <- as.character(filtered_fd[[groupCol]])
    rownames(filtered_fd) <- filtered_fd$feature_group
    rownames(filtered_assay) <- filtered_fd$feature_group
    
    list(featureDefinitions = filtered_fd, assay = filtered_assay)
})
