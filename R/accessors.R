# ==============================================================================
# accessors.R - Accessor Methods
# ==============================================================================

#' @rdname featureDefinitions
#' @export
setMethod("featureDefinitions", "CollapsedFeatures", function(object) {
    object@featureDefinitions
})

#' @rdname assay
#' @export
setMethod("assay", "CollapsedFeatures", function(object) {
    object@assay
})

#' @rdname originalFeatureDefinitions
#' @export
setMethod("originalFeatureDefinitions", "CollapsedFeatures", function(object) {
    object@originalFeatureDefinitions
})

#' @rdname originalAssay
#' @export
setMethod("originalAssay", "CollapsedFeatures", function(object) {
    object@originalAssay
})

#' @rdname lineage
#' @export
setMethod("lineage", "CollapsedFeatures", function(object) {
    object@lineage
})

#' @rdname traceLineage
#' @export
setMethod("traceLineage", "CollapsedFeatures",
function(object, featureId) {
    if (!featureId %in% names(object@lineage)) {
        stop(sprintf("Feature '%s' not found", featureId))
    }
    idx <- object@lineage[[featureId]]
    
    # Handle extra nesting if present
    if (is.list(idx)) idx <- idx[[1]]
    
    object@originalFeatureDefinitions[idx, ]
})

#' Show Method for CollapsedFeatures
#' @param object CollapsedFeatures object
#' @export
setMethod("show", "CollapsedFeatures",
function(object) {
    cat("CollapsedFeatures object\n")
    cat(sprintf("  Original features:  %d\n", nrow(object@originalFeatureDefinitions)))
    cat(sprintf("  Collapsed features: %d\n", nrow(object@featureDefinitions)))
    cat(sprintf("  Samples:            %d\n", ncol(object@assay)))
    cat("\nLayers applied:\n")
    for (i in seq_along(object@layerHistory)) {
        h <- object@layerHistory[[i]]
        cat(sprintf("  %d. %s: %d → %d (group: %s → collapse: %s)\n",
                    i, h$name, h$input_n, h$output_n,
                    paste(h$grouping_steps, collapse = "+"),
                    h$collapse_method))
    }
    cat("\nUse traceLineage(object, featureId) to trace any feature back to originals.\n")
})

#' @rdname plotLineageCorrelation
#' @export
setMethod("plotLineageCorrelation", "CollapsedFeatures",
function(object, featureId, transform = identity, main = NULL) {
    
    if (!featureId %in% names(object@lineage)) {
        stop(sprintf("Feature '%s' not found", featureId))
    }
    
    idx <- object@lineage[[featureId]]
    if (is.list(idx)) idx <- idx[[1]]
    
    if (length(idx) == 1) {
        message("Only one feature in lineage - nothing to correlate")
        return(invisible(NULL))
    }
    
    assay_sub <- object@originalAssay[idx, , drop = FALSE]
    assay_sub <- transform(assay_sub)
    assay_sub[!is.finite(assay_sub)] <- NA
    
    feat_names <- rownames(object@originalFeatureDefinitions)[idx]
    if (is.null(feat_names)) feat_names <- paste0("F", idx)
    rownames(assay_sub) <- feat_names
    
    cor_mat <- cor(t(assay_sub), use = "pairwise.complete.obs")
    
    if (is.null(main)) {
        main <- sprintf("%s (n=%d features)", featureId, length(idx))
    }
    
    if (length(idx) <= 6) {
        pairs(t(assay_sub), 
              main = main,
              pch = 19, 
              col = grDevices::rgb(0, 0, 0, 0.5),
              gap = 0.2,
              lower.panel = function(x, y, ...) {
                  points(x, y, ...)
                  r <- cor(x, y, use = "pairwise.complete.obs")
                  legend("topleft", legend = sprintf("r=%.2f", r), bty = "n", cex = 0.8)
              })
    } else {
        col_palette <- grDevices::colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(100)
        
        heatmap(cor_mat, 
                main = main,
                col = col_palette,
                symm = TRUE,
                margins = c(8, 8),
                scale = "none")
    }
    
    invisible(cor_mat)
})

#' @rdname summarizeLineage
#' @export
setMethod("summarizeLineage", "CollapsedFeatures",
function(object, featureId, transform = identity) {
    
    if (!featureId %in% names(object@lineage)) {
        stop(sprintf("Feature '%s' not found", featureId))
    }
    
    idx <- object@lineage[[featureId]]
    if (is.list(idx)) idx <- idx[[1]]
    
    fd <- object@originalFeatureDefinitions[idx, ]
    assay_sub <- object@originalAssay[idx, , drop = FALSE]
    assay_sub <- transform(assay_sub)
    assay_sub[!is.finite(assay_sub)] <- NA
    
    if (length(idx) > 1) {
        cor_mat <- cor(t(assay_sub), use = "pairwise.complete.obs")
        diag(cor_mat) <- NA
        cors <- cor_mat[upper.tri(cor_mat)]
    } else {
        cors <- NA
        cor_mat <- NULL
    }
    
    list(
        feature_id = featureId,
        n_original = length(idx),
        original_indices = idx,
        mz_range = range(fd$mzmed, na.rm = TRUE),
        rt_range = range(fd$rtmed, na.rm = TRUE),
        correlation_min = min(cors, na.rm = TRUE),
        correlation_max = max(cors, na.rm = TRUE),
        correlation_mean = mean(cors, na.rm = TRUE),
        correlation_matrix = cor_mat,
        feature_definitions = fd
    )
})
